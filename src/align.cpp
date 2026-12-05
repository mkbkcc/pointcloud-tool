// 命令行：真的拿两条点云跑一次配准。

#include <pct/cloud.h>
#include <pct/icp.h>
#include <pct/ply_reader.h>
#include <pct/ply_writer.h>
#include <pct/register.h>
#include <pct/voxel.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <exception>
#include <string>

namespace {

	const double kPi = 3.14159265358979323846;

	double rotationAngleDeg(const pct::RigidTransform& T) {
		const double tr = T.R[0][0] + T.R[1][1] + T.R[2][2];
		double c = (tr - 1.0) * 0.5;
		c = (c < -1.0) ? -1.0 : ((c > 1.0) ? 1.0 : c);
		return std::acos(c) * 180.0 / kPi;
	}

	void rotationAxis(const pct::RigidTransform& T, double out[3]) {
		out[0] = T.R[2][1] - T.R[1][2];
		out[1] = T.R[0][2] - T.R[2][0];
		out[2] = T.R[1][0] - T.R[0][1];
		const double len = std::sqrt(out[0] * out[0] + out[1] * out[1] + out[2] * out[2]);
		if (len > 1e-12) {
			out[0] /= len;
			out[1] /= len;
			out[2] /= len;
		}
	}

}  // namespace

int main(int argc, char** argv) {
	if (argc < 3) {
		std::fprintf(stderr, "usage: align <src.ply> <dst.ply> [-o out.ply] [--leaf V] "
			"[--iter N] [--clip V] [--trim R] [--trim-median K] [--trim-warmup N] "
			"[--ptp] [--allow-nonconverged]\n");
		return 2;
	}

	std::string srcPath = argv[1];
	std::string dstPath = argv[2];
	std::string outPath;
	double leafArg = 0.0;
	double trim = 0.0;
	double trimMedian = 0.0;
	int trimWarmup = 0;
	bool ptp = false;
	bool allowNonConv = false;
	double clip = 0.0;
	int iters = 60;

	for (int i = 3; i < argc; ++i) {
		const char* k = argv[i];
		if (i + 1 < argc && std::strcmp(k, "-o") == 0) {
			outPath = argv[++i];
		}
		else if (i + 1 < argc && std::strcmp(k, "--leaf") == 0) {
			leafArg = std::atof(argv[++i]);
		}
		else if (i + 1 < argc && std::strcmp(k, "--iter") == 0) {
			iters = std::atoi(argv[++i]);
		}
		else if (i + 1 < argc && std::strcmp(k, "--trim") == 0) {
			trim = std::atof(argv[++i]);
		}
		else if (i + 1 < argc && std::strcmp(k, "--trim-median") == 0) {
			trimMedian = std::atof(argv[++i]);
		}
		else if (i + 1 < argc && std::strcmp(k, "--trim-warmup") == 0) {
			trimWarmup = std::atoi(argv[++i]);
		}
		else if (std::strcmp(k, "--ptp") == 0) {
			ptp = true;
		}
		else if (std::strcmp(k, "--allow-nonconverged") == 0) {
			allowNonConv = true;
		}
		else if (i + 1 < argc && std::strcmp(k, "--clip") == 0) {
			clip = std::atof(argv[++i]);
		}
		else {
			std::fprintf(stderr, "未知参数: %s\n", k);
			return 2;
		}
	}

	try {
		const pct::Cloud a = pct::readPly(srcPath);
		const pct::Cloud b = pct::readPly(dstPath);
		if (a.size() < 3 || b.size() < 3) {
			std::fprintf(stderr, "点太少（< 3），配准没有意义\n");
			return 1;
		}

		const pct::Bounds ba = a.bounds();
		const pct::Bounds bb = b.bounds();
		const double dx = std::max(ba.max.x, bb.max.x) - std::min(ba.min.x, bb.min.x);
		const double dy = std::max(ba.max.y, bb.max.y) - std::min(ba.min.y, bb.min.y);
		const double dz = std::max(ba.max.z, bb.max.z) - std::min(ba.min.z, bb.min.z);
		const double diag = std::sqrt(dx * dx + dy * dy + dz * dz);
		const double leaf = (leafArg > 0.0) ? leafArg : diag / 200.0;

		const pct::Cloud da = pct::voxelDownsample(a, static_cast<float>(leaf));
		const pct::Cloud db = pct::voxelDownsample(b, static_cast<float>(leaf));
		const pct::PointSet pa = pct::toPointSet(da);
		const pct::PointSet pb = pct::toPointSet(db);

		std::printf("src %zu -> %zu   dst %zu -> %zu   leaf %.4f (%s)\n",
			a.size(), pa.size(), b.size(), pb.size(), leaf,
			(leafArg > 0.0) ? "手工 --leaf" : "自动 = 对角线/200");
		if (pa.size() < 100 || pb.size() < 100) {
			std::fprintf(stderr, "体素后点数过少 —— leaf 太大\n");
			return 1;
		}

		pct::IcpOptions opt;
		opt.maxIterations = iters;
		opt.trimRatio = (trim > 0.0 && trim < 1.0) ? trim : 0.0;
		opt.trimMedianK = (trimMedian > 0.0) ? trimMedian : 0.0;
		opt.trimWarmup = (trimWarmup > 0) ? trimWarmup : 0;
		opt.pointToPlane = ptp;
		opt.maxCorrespondenceDistance = clip;
		if (opt.pointToPlane) {
			std::printf("误差度量：点到面（dst 法线 k=%d）\n", opt.normalK);
		}
		if (opt.trimRatio > 0.0) {
			std::printf("trim 开：每轮保留最近 %.0f%% 的对应点\n", opt.trimRatio * 100.0);
		}
		if (opt.trimMedianK > 0.0) {
			std::printf("trim（自适应）开：截在距离中位数的 %.1f 倍，前 %d 轮预热不 trim\n",
				opt.trimMedianK, opt.trimWarmup);
		}

		const pct::IcpResult r = pct::icp(pa, pb, pct::RigidTransform{}, opt);

		const double ang = rotationAngleDeg(r.T);
		double ax[3];
		rotationAxis(r.T, ax);

		std::printf("transform: %.3fdeg", ang);
		if (ang > 0.01) {
			std::printf("  axis (%+.3f %+.3f %+.3f)", ax[0], ax[1], ax[2]);
		}
		std::printf("\n");
		std::printf("t = %+.4f %+.4f %+.4f\n", r.T.t[0], r.T.t[1], r.T.t[2]);
		// 两组数分开打：iter_* 是收敛历史（可能只算 trim 子集），
		// final_* 是最终 T 下重新匹配的全对应点，两者的 pairs 不是一回事。
		std::printf("iter  rmse %.5f  pairs %zu   iters %d/%d   conv %s\n",
			r.rmse, r.pairs, r.iterations, opt.maxIterations,
			r.converged ? "yes" : "no");
		std::printf("final rmse %.5f  pairs %zu\n", r.finalRmse, r.finalPairs);

		// 同一条点云配自己，正确结果是恒等：角度和平移都要接近 0。
		// 只看角度会漏掉「旋转为 0、平移不为 0」这种错误。
		if (srcPath == dstPath) {
			const double tn = std::sqrt(r.T.t[0] * r.T.t[0] + r.T.t[1] * r.T.t[1] +
				r.T.t[2] * r.T.t[2]);
			if (ang > 0.5 || tn > 1e-3) {
				std::fprintf(stderr, "self-align 得到 %.3fdeg / |t|=%.2e，应为恒等\n", ang, tn);
				return 4;
			}
		}

		// 没收敛就不算成功：不写文件、返回非零，避免被自动化流程当成完成
		if (!r.converged && !allowNonConv) {
			std::fprintf(stderr, "not converged (%d/%d)；确需保底结果请加 --allow-nonconverged\n",
				r.iterations, opt.maxIterations);
			return 3;
		}

		if (!outPath.empty()) {
			const pct::PointSet moved = pct::applyTransform(pa, r.T);
			pct::Cloud out;
			out.reserve(moved.size());
			for (const pct::PointD& q : moved) {
				out.push(pct::Point{ static_cast<float>(q[0]), static_cast<float>(q[1]),
					static_cast<float>(q[2]) });
			}
			pct::writePly(outPath, out);
			std::printf("wrote %zu points -> %s\n", out.size(), outPath.c_str());
		}
	}
	catch (const std::exception& e) {
		std::fprintf(stderr, "error: %s\n", e.what());
		return 1;
	}
	return 0;
}
