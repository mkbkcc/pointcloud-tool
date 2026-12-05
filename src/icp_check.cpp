// ICP 的验收。分四段，每段只回答一个问题：

#include <pct/cloud.h>
#include <pct/icp.h>
#include <pct/kdtree.h>
#include <pct/ply_reader.h>
#include <pct/voxel.h>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <exception>
#include <random>
#include <string>
#include <vector>

namespace {

	using pct::Cloud;
	using pct::IcpOptions;
	using pct::IcpResult;
	using pct::KdTree;
	using pct::Point;
	using pct::PointD;
	using pct::PointSet;
	using pct::RigidTransform;

	const double kPi = 3.14159265358979323846;

	PointSet cubeSurface(std::size_t n, double half, unsigned seed) {
		std::mt19937 rng(seed);
		std::uniform_real_distribution<double> u(-half, half);
		std::uniform_int_distribution<int> axis(0, 2);
		std::uniform_int_distribution<int> side(0, 1);

		PointSet out;
		out.reserve(n);
		for (std::size_t k = 0; k < n; ++k) {
			double p[3] = { u(rng), u(rng), u(rng) };
			p[axis(rng)] = (side(rng) == 0) ? -half : half;
			out.push_back(PointD{ p[0], p[1], p[2] });
		}
		return out;
	}

	// 绕任意轴旋转 + 平移（Rodrigues）。轴不必事先归一化。
	RigidTransform makeTransform(double ax, double ay, double az, double degrees,
		const double t[3]) {
		const double len = std::sqrt(ax * ax + ay * ay + az * az);
		ax /= len;
		ay /= len;
		az /= len;

		const double a = degrees * kPi / 180.0;
		const double c = std::cos(a);
		const double s = std::sin(a);
		const double v = 1.0 - c;

		RigidTransform T;
		T.R[0][0] = c + ax * ax * v;
		T.R[0][1] = ax * ay * v - az * s;
		T.R[0][2] = ax * az * v + ay * s;
		T.R[1][0] = ay * ax * v + az * s;
		T.R[1][1] = c + ay * ay * v;
		T.R[1][2] = ay * az * v - ax * s;
		T.R[2][0] = az * ax * v - ay * s;
		T.R[2][1] = az * ay * v + ax * s;
		T.R[2][2] = c + az * az * v;

		T.t[0] = t[0];
		T.t[1] = t[1];
		T.t[2] = t[2];
		return T;
	}

	double rotErrorDeg(const RigidTransform& got, const RigidTransform& truth) {
		double tr = 0.0;
		for (int i = 0; i < 3; ++i) {
			for (int k = 0; k < 3; ++k) {
				tr += got.R[i][k] * truth.R[i][k];
			}
		}
		double c = (tr - 1.0) * 0.5;
		c = std::max(-1.0, std::min(1.0, c));
		return std::acos(c) * 180.0 / kPi;
	}

	double maxAbsT(const RigidTransform& got, const RigidTransform& truth) {
		double worst = 0.0;
		for (int i = 0; i < 3; ++i) {
			worst = std::max(worst, std::fabs(got.t[i] - truth.t[i]));
		}
		return worst;
	}

	bool isIdentity(const RigidTransform& T) {
		for (int i = 0; i < 3; ++i) {
			for (int j = 0; j < 3; ++j) {
				const double want = (i == j) ? 1.0 : 0.0;
				if (std::fabs(T.R[i][j] - want) > 1e-12) {
					return false;
				}
			}
			if (std::fabs(T.t[i]) > 1e-12) {
				return false;
			}
		}
		return true;
	}

	void line(const char* name, const char* verdict, const IcpResult& r, double ang,
		double dt, double rmse) {
		std::printf("%-24s %-8s iters=%2d conv=%s  ang=%9.4fdeg  dt=%.2e  rmse=%.2e\n",
			name, verdict, r.iterations, r.converged ? "yes" : "no ", ang, dt, rmse);
	}


	struct Cell {
		double ang;         // 与真值的旋转角度差（度），越小越好
		double dt;          // 与真值的平移最大分量差
		int iters;
		bool converged;
	};

	const double kTruthDeg = 20.0;  // 真值旋转角：绕 z 轴
	const double kResiduals[] = { 0.0, 5.0, 10.0, 15.0, 20.0, 30.0, 45.0, 90.0 };
	const int kOverlaps[] = { 100, 80, 50 };
	constexpr int kResCount = static_cast<int>(sizeof(kResiduals) / sizeof(kResiduals[0]));
	constexpr int kOvlCount = static_cast<int>(sizeof(kOverlaps) / sizeof(kOverlaps[0]));

	Cell probe(const PointSet& src, const PointSet& dst, const RigidTransform& truth,
		double residual) {
		const double zero[3] = { 0.0, 0.0, 0.0 };
		const RigidTransform init = makeTransform(0.0, 0.0, 1.0, kTruthDeg - residual, zero);
		const IcpResult r = pct::icp(src, dst, init);
		return Cell{ rotErrorDeg(r.T, truth), maxAbsT(r.T, truth), r.iterations, r.converged };
	}

	int tableMode() {
		const PointSet cloud = cubeSurface(800, 2.0, 2024u);
		const double t1[3] = { 0.8, -0.5, 0.3 };
		const RigidTransform truth = makeTransform(0.0, 0.0, 1.0, kTruthDeg, t1);
		const PointSet dst = pct::applyTransform(cloud, truth);

		Cell cells[kResCount][kOvlCount];
		for (int o = 0; o < kOvlCount; ++o) {
			const std::size_t keep =
				(cloud.size() * static_cast<std::size_t>(kOverlaps[o])) / 100;
			const PointSet sub(dst.begin(), dst.begin() + static_cast<std::ptrdiff_t>(keep));
			for (int i = 0; i < kResCount; ++i) {
				cells[i][o] = probe(cloud, sub, truth, kResiduals[i]);
			}
		}

		std::printf("> 数据：立方体表面 800 点，真值 = 绕 z 转 %.0f° + 平移 (%.1f, %.1f, %.1f)\n",
			kTruthDeg, t1[0], t1[1], t1[2]);
		std::printf("> 复现：`icp_check --table`　下列数字全部由本次运行算出\n\n");

		std::printf("**角度偏差（度）** — 加粗表示回到真值（< 1°）\n\n");
		std::printf("| 初值残差 | 重叠 100%% | 重叠 80%% | 重叠 50%% |\n");
		std::printf("|---:|---:|---:|---:|\n");
		for (int i = 0; i < kResCount; ++i) {
			std::printf("| %.0f° ", kResiduals[i]);
			for (int o = 0; o < kOvlCount; ++o) {
				const double a = cells[i][o].ang;
				if (a < 1.0) {
					std::printf("| **%.3f** ", a);
				}
				else {
					std::printf("| %.2f ", a);
				}
			}
			std::printf("|\n");
		}

		std::printf("\n**迭代轮数**（上限 %d）— `*` 表示撞上限退出、未达 ΔRMSE 阈值\n\n",
			IcpOptions{}.maxIterations);
		std::printf("| 初值残差 | 100%% | 80%% | 50%% |\n");
		std::printf("|---:|---:|---:|---:|\n");
		for (int i = 0; i < kResCount; ++i) {
			std::printf("| %.0f° ", kResiduals[i]);
			for (int o = 0; o < kOvlCount; ++o) {
				std::printf("| %d%s ", cells[i][o].iters,
					cells[i][o].converged ? "" : "*");
			}
			std::printf("|\n");
		}

		double edge = -1.0;
		for (int i = 0; i < kResCount; ++i) {
			if (cells[i][0].ang < 1.0) {
				edge = kResiduals[i];
			}
			else {
				break;
			}
		}

		std::printf("\n读法：\n");
		std::printf("- 加粗只说明「落到了真值」，不说明「一开始就对」—— 0° 那行本来就在真值上。\n");
		std::printf("- 同一行从左到右变差，是重叠度降低的代价，不是实现退化。\n");
		std::printf("- 带 `*` 的格子可能角度小也可能角度大：它还在动，谈不上收敛。\n");
		std::printf("- 重叠 50%% 那列的平移偏差会被放大，因为丢点后重心移位，"
			"t 是从重心算出来的 —— 这是数据性质，不是配准错。\n");
		if (edge >= 0.0) {
			std::printf("\n结论：重叠 100%% 时，初值残差不超过 %.0f° 都能收敛到真值；"
				"超过即落入局部极小。\n", edge);
		}
		else {
			std::printf("\n警告：连 0° 初值都没回到真值。先查实现，别急着看边界。\n");
		}
		return 0;
	}


	struct RealArgs {
		std::string a;
		std::string b;
		double leaf = 0.0;     // 0 = 自动（两云合并包围盒对角线 / 200）
		double clip = 0.0;     // 0 = 不设对应点距离上限
		double expect = -1.0;  // < 0 = 未给：没有真值，只报还原角
		int axis = 1;          // 0 = x / 1 = y / 2 = z，转台轴，只影响 --sweep
		bool sweep = false;
		bool coarse = false;   // 只跑一维粗搜索，不跑 ICP 判定
	};

	RigidTransform axisRotation(int axis, double deg) {
		const double ax = (axis == 0) ? 1.0 : 0.0;
		const double ay = (axis == 1) ? 1.0 : 0.0;
		const double az = (axis == 2) ? 1.0 : 0.0;
		const double zero[3] = { 0.0, 0.0, 0.0 };
		return makeTransform(ax, ay, az, deg, zero);
	}

	// R 的旋转角：tr(R) = 1 + 2cos(theta)。和 rotErrorDeg 的差别是这里不需要真值。
	double rotationAngleDeg(const RigidTransform& T) {
		double tr = 0.0;
		for (int i = 0; i < 3; ++i) {
			tr += T.R[i][i];
		}
		double c = (tr - 1.0) * 0.5;
		c = std::max(-1.0, std::min(1.0, c));
		return std::acos(c) * 180.0 / kPi;
	}

	void rotationAxis(const RigidTransform& T, double out[3]) {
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

	double overlapRatio(const PointSet& src, const PointSet& dst, const RigidTransform& T,
		double thr) {
		if (src.empty() || dst.empty()) {
			return 0.0;
		}
		Cloud dc;
		dc.reserve(dst.size());
		for (const PointD& q : dst) {
			dc.push(Point{ static_cast<float>(q[0]), static_cast<float>(q[1]),
				static_cast<float>(q[2]) });
		}
		const KdTree tree(dc);
		const PointSet moved = pct::applyTransform(src, T);
		const double thr2 = thr * thr;
		std::size_t hit = 0;
		for (const PointD& p : moved) {
			const Point qf{ static_cast<float>(p[0]), static_cast<float>(p[1]),
				static_cast<float>(p[2]) };
			const std::vector<std::size_t> idx = tree.knn(qf, 1);
			if (idx.empty()) {
				continue;
			}
			if (pct::squaredDist(p, dst[idx[0]]) <= thr2) {
				++hit;
			}
		}
		return static_cast<double>(hit) / static_cast<double>(src.size());
	}

	bool loadCloud(const std::string& path, Cloud& out, const char* role) {
		try {
			out = pct::readPly(path);
		}
		catch (const std::exception& e) {
			std::printf("[%s] 读取失败：%s\n", role, e.what());
			return false;
		}
		const pct::Bounds b = out.bounds();
		std::printf("[%s] %s  raw %zu 点", role, path.c_str(), out.size());
		if (b.valid) {
			std::printf("  (%.2f %.2f %.2f) ~ (%.2f %.2f %.2f)",
				b.min.x, b.min.y, b.min.z, b.max.x, b.max.y, b.max.z);
		}
		std::printf("\n");
		return true;
	}


	PointD meanOf(const PointSet& p) {
		PointD c{ 0.0, 0.0, 0.0 };
		if (p.empty()) {
			return c;
		}
		for (const PointD& q : p) {
			c[0] += q[0];
			c[1] += q[1];
			c[2] += q[2];
		}
		const double n = static_cast<double>(p.size());
		c[0] /= n;
		c[1] /= n;
		c[2] /= n;
		return c;
	}

	struct CoarseStat {
		double rmse = 0.0;
		double farPct = 0.0;
		bool ok = false;
	};

	CoarseStat coarseEval(const PointSet& src, const PointSet& dst, const KdTree& tree,
		int axis, double deg, double farThr) {
		CoarseStat s;
		if (src.empty() || dst.empty()) {
			return s;
		}
		RigidTransform T = axisRotation(axis, deg);
		const PointD cs = meanOf(src);
		const PointD cd = meanOf(dst);
		for (int i = 0; i < 3; ++i) {
			T.t[i] = cd[i] - (T.R[i][0] * cs[0] + T.R[i][1] * cs[1] + T.R[i][2] * cs[2]);
		}
		const PointSet moved = pct::applyTransform(src, T);
		const double far2 = farThr * farThr;
		double sum2 = 0.0;
		std::size_t far = 0;
		std::size_t n = 0;
		for (const PointD& p : moved) {
			const Point qf{ static_cast<float>(p[0]), static_cast<float>(p[1]),
				static_cast<float>(p[2]) };
			const std::vector<std::size_t> idx = tree.knn(qf, 1);
			if (idx.empty()) {
				continue;
			}
			const double d2 = pct::squaredDist(p, dst[idx[0]]);
			sum2 += d2;
			if (d2 > far2) {
				++far;
			}
			++n;
		}
		if (n == 0) {
			return s;
		}
		s.rmse = std::sqrt(sum2 / static_cast<double>(n));
		s.farPct = 100.0 * static_cast<double>(far) / static_cast<double>(n);
		s.ok = true;
		return s;
	}

	double signedAngleDeg(const RigidTransform& T, int axis) {
		const double mag = rotationAngleDeg(T);
		if (mag < 1e-9) {
			return 0.0;
		}
		double ax[3];
		rotationAxis(T, ax);
		return (ax[axis] >= 0.0) ? mag : -mag;
	}

	int coarseMode(const PointSet& src, const PointSet& dst, const RealArgs& a, double leaf) {
		Cloud dc;
		dc.reserve(dst.size());
		for (const PointD& q : dst) {
			dc.push(Point{ static_cast<float>(q[0]), static_cast<float>(q[1]),
				static_cast<float>(q[2]) });
		}
		const KdTree tree(dc);
		const double farThr = 5.0 * leaf;

		const char* axisName = (a.axis == 0) ? "x" : ((a.axis == 1) ? "y" : "z");
		std::printf("\n-- 一维粗搜索：绕 %s 轴，θ∈[-90°, 90°]，质心对齐，暴力最近邻 --\n", axisName);
		std::printf("   不调用 ICP、不依赖初值。但平移被锁死成「质心重合」，\n");
		std::printf("   所以最低点只是**候选生成器**，不是真值 —— 实测在 000→045 上偏 5.3°。\n");
		std::printf("   far%% = 最近邻距离超过 %.4f（5×leaf）的点占比\n\n", farThr);

		const int kLo = -90;
		const int kHi = 90;
		const int kSpan = kHi - kLo + 1;
		std::vector<double> rmse(static_cast<std::size_t>(kSpan), 0.0);
		std::vector<double> farp(static_cast<std::size_t>(kSpan), 0.0);
		std::vector<char> have(static_cast<std::size_t>(kSpan), 0);

		double bestDeg = 0.0;
		double bestRmse = 1e300;
		double loVal = 1e300;
		double hiVal = 0.0;
		for (int i = 0; i < kSpan; ++i) {
			const double deg = static_cast<double>(kLo + i);
			const CoarseStat s = coarseEval(src, dst, tree, a.axis, deg, farThr);
			if (!s.ok) {
				continue;
			}
			rmse[static_cast<std::size_t>(i)] = s.rmse;
			farp[static_cast<std::size_t>(i)] = s.farPct;
			have[static_cast<std::size_t>(i)] = 1;
			loVal = std::min(loVal, s.rmse);
			hiVal = std::max(hiVal, s.rmse);
			if (s.rmse < bestRmse) {
				bestRmse = s.rmse;
				bestDeg = deg;
			}
		}
		if (hiVal <= loVal) {
			std::printf("所有角度 rmse 相同 —— 数据退化，粗搜索没有意义\n");
			return 1;
		}

		// 条形越短越好：长度按 rmse 在 [lo, hi] 里的相对位置画。
		const auto makeBar = [&](double v) {
			std::string bar;
			int len = static_cast<int>(28.0 * (v - loVal) / (hiVal - loVal) + 0.5);
			if (len < 0) len = 0;
			if (len > 28) len = 28;
			bar.assign(static_cast<std::size_t>(len), '#');
			return bar;
		};

		std::printf("  %6s  %11s  %7s  %s\n", "θ(°)", "rmse", "far%", "rmse 由低到高");
		std::printf("  %6s  %11s  %7s  %s\n", "------", "-----------", "-------",
			"-----------------------------");
		for (int i = 0; i < kSpan; i += 5) {
			if (!have[static_cast<std::size_t>(i)]) {
				continue;
			}
			const int d = kLo + i;
			const double v = rmse[static_cast<std::size_t>(i)];
			const double fp = farp[static_cast<std::size_t>(i)];
			std::printf("  %+6d  %11.6f  %6.1f%%  %s%s\n", d, v, fp, makeBar(v).c_str(),
				(std::fabs(static_cast<double>(d) - bestDeg) < 0.5) ? "  <-最低" : "");
		}

		// 细扫：在粗扫的最低点附近 ±1.5°，步长 0.02°。
		double fineDeg = bestDeg;
		double fineRmse = bestRmse;
		double fineFar = 0.0;
		for (int k = -75; k <= 75; ++k) {
			const double deg = bestDeg + static_cast<double>(k) * 0.02;
			const CoarseStat s = coarseEval(src, dst, tree, a.axis, deg, farThr);
			if (s.ok && s.rmse < fineRmse) {
				fineRmse = s.rmse;
				fineDeg = deg;
				fineFar = s.farPct;
			}
		}
		if (fineFar == 0.0) {
			const CoarseStat s = coarseEval(src, dst, tree, a.axis, fineDeg, farThr);
			fineFar = s.farPct;
		}

		std::printf("\n最低点：θ = %+.2f°   rmse = %.6f   far%% = %.1f%%\n",
			fineDeg, fineRmse, fineFar);

		const double contrast = (loVal > 0.0) ? (hiVal / loVal) : 0.0;
		const bool weak = (contrast < 2.0) || (fineFar > 75.0);
		std::printf("-- 可配准性：对比度 %.2f×（≥2.0 才有谷）   最优点 far%% %.1f%%（≤75%% 才够重叠）--\n",
			contrast, fineFar);
		if (weak) {
			std::printf("   !! 该帧对无旋转约束力：下面的角度不可引用，只能说明「配不上」。\n");
		}

		if (a.expect >= 0.0) {
			const CoarseStat sp = coarseEval(src, dst, tree, a.axis, +a.expect, farThr);
			const CoarseStat sn = coarseEval(src, dst, tree, a.axis, -a.expect, farThr);
			const double bigger = std::max(sp.rmse, sn.rmse);
			const double ratio = (bigger > 0.0) ? (std::fabs(sp.rmse - sn.rmse) / bigger) : 0.0;
			std::printf("--expect %.1f° 两侧对照：+%.1f° → rmse %.6f   -%.1f° → rmse %.6f\n",
				a.expect, a.expect, sp.rmse, a.expect, sn.rmse);
			if (ratio < 0.2) {
				std::printf("   两侧差 %.1f%% < 20%%，符号不可判定（这是噪声，不是方向）。\n",
					ratio * 100.0);
			}
			else {
				std::printf("   两侧差 %.0f%%，数据偏向%s方向。\n", ratio * 100.0,
					(sp.rmse < sn.rmse) ? "正" : "负");
			}
		}

		// 关键一步：拿曲线最低点当初值再跑 ICP。
		IcpOptions opt;
		opt.maxIterations = 60;
		opt.maxCorrespondenceDistance = a.clip;
		const RigidTransform init = axisRotation(a.axis, fineDeg);
		const IcpResult r = pct::icp(src, dst, init, opt);
		const double ang = signedAngleDeg(r.T, a.axis);
		double ax[3];
		rotationAxis(r.T, ax);

		std::printf("\n-- 用粗搜索的 θ 当初值，再上 ICP --\n");
		std::printf("初值 %+.2f°  ->  收敛到 %+.3f°   iters=%d/%d conv=%s  rmse=%.6f\n",
			fineDeg, ang, r.iterations, opt.maxIterations, r.converged ? "yes" : "no", r.rmse);
		std::printf("轴=(%+.3f %+.3f %+.3f)\n", ax[0], ax[1], ax[2]);

		const double drift = std::fabs(ang - fineDeg);
		const double drop = (fineRmse > 0.0) ? (1.0 - r.rmse / fineRmse) * 100.0 : 0.0;

		if (!r.converged) {
			std::printf("\n读法：ICP 撞到 %d 轮上限仍未收敛（还在移动），\n"
				"      「走了 %.2f°」只说明它没停，不构成任何结论。\n",
				opt.maxIterations, drift);
			return 0;
		}
		if (weak) {
			std::printf("\n读法：可配准性不达标（对比度或重叠度不够），\n"
				"      ICP 仍然会给出一个数，但那个数没有意义。\n");
			return 0;
		}

		std::printf("\n读法：\n");
		std::printf("- 粗搜索最低点 %+.2f° 只在「平移 = 质心重合」这个约束下最优，"
			"不是真值（实测 000→045 上比 ICP 最终解偏 5.3°）。\n", fineDeg);
		std::printf("- ICP 从它出发走了 %.2f°%s\n", drift,
			(drift < 1.0) ? "：基本原地不动，说明解掉平移约束后没有别的谷。"
			              : "：明显偏离，说明最低点在质心约束之外。");
		std::printf("- rmse 下降 %+.1f%%：%s\n", drop,
			(drop > 5.0) ? "ICP 确实把残差压下去了，细节层面还有可对齐的余量。"
			             : "两者残差接近，ICP 只是在已有附近微调。");
		return 0;
	}

	int realMode(const RealArgs& a) {
		Cloud rawA;
		Cloud rawB;
		if (!loadCloud(a.a, rawA, "src") || !loadCloud(a.b, rawB, "dst")) {
			return 1;
		}
		if (rawA.size() < 3 || rawB.size() < 3) {
			std::printf("点太少（< 3），配准没有意义\n");
			return 1;
		}

		const pct::Bounds ba = rawA.bounds();
		const pct::Bounds bb = rawB.bounds();
		const double dx = std::max(ba.max.x, bb.max.x) - std::min(ba.min.x, bb.min.x);
		const double dy = std::max(ba.max.y, bb.max.y) - std::min(ba.min.y, bb.min.y);
		const double dz = std::max(ba.max.z, bb.max.z) - std::min(ba.min.z, bb.min.z);
		const double diag = std::sqrt(dx * dx + dy * dy + dz * dz);
		const double leaf = (a.leaf > 0.0) ? a.leaf : diag / 200.0;

		const Cloud dsA = pct::voxelDownsample(rawA, static_cast<float>(leaf));
		const Cloud dsB = pct::voxelDownsample(rawB, static_cast<float>(leaf));
		const PointSet src = pct::toPointSet(dsA);
		const PointSet dst = pct::toPointSet(dsB);

		std::printf("\n合并包围盒对角线 %.3f   leaf = %.4f (%s)\n", diag, leaf,
			(a.leaf > 0.0) ? "手工 --leaf" : "自动 = 对角线/200");
		std::printf("体素后  src %zu -> %zu   dst %zu -> %zu\n",
			rawA.size(), src.size(), rawB.size(), dst.size());
		if (src.size() < 100 || dst.size() < 100) {
			std::printf("体素后点数过少 —— leaf 太大了，取对角线/400 再试\n");
			return 1;
		}

		// --coarse：只跑一维粗搜索。放在 ICP 之前，因为它是不依赖初值的裁判。
		if (a.coarse) {
			return coarseMode(src, dst, a, leaf);
		}

		IcpOptions opt;
		opt.maxIterations = 60;          // 真实数据对应关系每轮都在变，30 轮常常不够
		opt.maxCorrespondenceDistance = a.clip;

		const IcpResult r0 = pct::icp(src, dst, RigidTransform{}, opt);
		const double ang0 = rotationAngleDeg(r0.T);
		double ax0[3];
		rotationAxis(r0.T, ax0);
		const double thr = 3.0 * leaf;
		const double ovl = overlapRatio(src, dst, r0.T, thr);

		std::printf("\n-- 单次：初值 = 单位旋转（不预设任何角度）--\n");
		std::printf("iters=%2d/%d  conv=%-3s  rmse=%.4f  重叠≈%.1f%% (阈值 %.4f)\n",
			r0.iterations, opt.maxIterations, r0.converged ? "yes" : "no", r0.rmse,
			ovl * 100.0, thr);
		std::printf("还原旋转 %.3f°", ang0);
		if (ang0 > 0.01) {
			std::printf("  轴=(%+.3f %+.3f %+.3f)", ax0[0], ax0[1], ax0[2]);
		}
		std::printf("\nt=(%+.4f %+.4f %+.4f)\n", r0.T.t[0], r0.T.t[1], r0.T.t[2]);

		// 汇总：单次那一格先占位，扫描里更近的格子可以替换它。
		double bestErr = (a.expect >= 0.0) ? std::fabs(ang0 - a.expect) : -1.0;
		double bestGot = ang0;
		int bestInit = -1;   // -1 = 「单位旋转」那一格，不是某个角度

		if (a.sweep) {
			const int kInits[] = { 0, 15, 30, 45, 60, 75, 90 };
			const int kN = static_cast<int>(sizeof(kInits) / sizeof(kInits[0]));
			double gotDeg[7] = { 0.0 };
			double errDeg[7] = { 0.0 };
			int iters[7] = { 0 };
			bool conv[7] = { false };

			for (int i = 0; i < kN; ++i) {
				const RigidTransform init = axisRotation(a.axis, static_cast<double>(kInits[i]));
				const IcpResult r = pct::icp(src, dst, init, opt);
				gotDeg[i] = rotationAngleDeg(r.T);
				errDeg[i] = (a.expect >= 0.0) ? std::fabs(gotDeg[i] - a.expect) : -1.0;
				iters[i] = r.iterations;
				conv[i] = r.converged;
			}

			const char* axisName = (a.axis == 0) ? "x" : ((a.axis == 1) ? "y" : "z");
			std::printf("\n-- 初值扫描：绕 %s 轴 --\n\n", axisName);
			if (a.expect >= 0.0) {
				std::printf("| 初值 | 初值残差 | 还原角 | 与 %.1f° 差 | 轮数 | conv |\n", a.expect);
				std::printf("|---:|---:|---:|---:|---:|:---:|\n");
			}
			else {
				std::printf("| 初值 | 还原角 | 轮数 | conv |\n");
				std::printf("|---:|---:|---:|:---:|\n");
			}
			for (int i = 0; i < kN; ++i) {
				if (a.expect >= 0.0) {
					const double res = std::fabs(static_cast<double>(kInits[i]) - a.expect);
					std::printf("| %d° | %.1f° | %.2f° | %.2f | %d | %s |\n",
						kInits[i], res, gotDeg[i], errDeg[i], iters[i], conv[i] ? "yes" : "no");
				}
				else {
					std::printf("| %d° | %.2f° | %d | %s |\n",
						kInits[i], gotDeg[i], iters[i], conv[i] ? "yes" : "no");
				}
			}

			if (a.expect >= 0.0) {
				for (int i = 0; i < kN; ++i) {
					if (errDeg[i] < bestErr) {
						bestErr = errDeg[i];
						bestGot = gotDeg[i];
						bestInit = kInits[i];
					}
				}
			}
		}

		if (a.expect < 0.0) {
			std::printf("\n结论：未给 --expect，只能报还原角，无法判断对错。\n");
			std::printf("      Stanford bunny 转台序列每 45° 一帧，可加 --expect 45 对照。\n");
			return 0;
		}

		const bool ok = bestErr < 2.0;
		std::printf("\n结论：");
		if (bestInit < 0) {
			std::printf("单位旋转初值直接收敛到 %.2f°（期望 %.1f°，差 %.2f°）",
				bestGot, a.expect, bestErr);
		}
		else {
			std::printf("初值 %d° 收敛到 %.2f°（期望 %.1f°，差 %.2f°）",
				bestInit, bestGot, a.expect, bestErr);
		}
		std::printf("%s\n", ok ? "  -> PASS" : "  -> FAIL");
		if (!ok) {
			std::printf("      三步排查，顺序不能反：\n");
			std::printf("      1) --coarse 看可配准性：对比度 <2× 或 far%% >75%% 时，这一对本来就没解，\n");
			std::printf("         任何角度都不该当结论（bun045→090 就是这种）。\n");
			std::printf("      2) 校验 --expect 本身：它可能来自文件名（标称），而标称不一定等于实际。\n");
			std::printf("         bunny 的 bun.conf 里 bun045 记的是 34.28°，与文件名 45° 差 10.7°。\n");
			std::printf("      3) 轴对不对：换成 --axis x / --axis z 各跑一次，轴错时整张表都是乱的。\n");
			std::printf("      三步都过了，才轮到怀疑实现。\n");
		}
		return ok ? 0 : 1;
	}


	struct SynthArgs {
		std::string file;
		double leaf = 0.0;
		int axis = 1;
		double angle = 0.0;   // 0 = 用默认三档（15 / 30 / 45）
		double noise = 0.0;   // 高斯噪声 σ（世界单位）；0 = 不加
		double trim = 0.0;    // trimmed ICP 固定比例；(0,1) 生效
		double trimMedian = 0.0;  // 自适应 trim 的 k 倍中位数；0 = 关
		int trimWarmup = 0;       // 前 N 轮不 trim（精修阶段预热）；0 = 立即
		bool ptp = false;         // 点到面
	};

	unsigned long long mix64(std::size_t v, unsigned salt) {
		unsigned long long h = static_cast<unsigned long long>(v)
			+ 0x9e3779b97f4a7c15ULL * static_cast<unsigned long long>(salt + 1u);
		h ^= h >> 33;
		h *= 0xff51afd7ed558ccdULL;
		h ^= h >> 33;
		h *= 0xc4ceb9fe1a85ec53ULL;
		h ^= h >> 33;
		return h;
	}

	// 映射到 (0, 1)：取高 53 位，正好是 double 尾数的宽度，不丢精度也不产生 1.0。
	double uni01(std::size_t v, unsigned salt) {
		return static_cast<double>(mix64(v, salt) >> 11) * (1.0 / 9007199254740992.0);
	}

	PointSet keepRandom(const PointSet& p, double ratio, unsigned seed) {
		const std::size_t keep =
			static_cast<std::size_t>(static_cast<double>(p.size()) * ratio);
		if (keep == 0 || keep >= p.size()) {
			return p;
		}

		const auto key = [seed](std::size_t i) {
			return mix64(i, seed);
		};

		std::vector<std::size_t> idx(p.size());
		for (std::size_t i = 0; i < p.size(); ++i) {
			idx[i] = i;
		}
		std::sort(idx.begin(), idx.end(), [&key](std::size_t a, std::size_t b) {
			const unsigned long long ka = key(a);
			const unsigned long long kb = key(b);
			return (ka != kb) ? (ka < kb) : (a < b);
		});
		idx.resize(keep);

		PointSet out;
		out.reserve(keep);
		for (std::size_t i : idx) {
			out.push_back(p[i]);
		}
		return out;
	}

	PointSet keepSlab(const PointSet& p, double ratio, int cutAxis) {
		const std::size_t keep = static_cast<std::size_t>(static_cast<double>(p.size()) * ratio);
		if (keep == 0 || keep >= p.size()) {
			return p;
		}
		std::vector<double> v;
		v.reserve(p.size());
		for (const PointD& q : p) {
			v.push_back(q[static_cast<std::size_t>(cutAxis)]);
		}
		std::sort(v.begin(), v.end());
		const double thr = v[keep - 1];
		PointSet out;
		out.reserve(keep);
		for (const PointD& q : p) {
			if (q[static_cast<std::size_t>(cutAxis)] <= thr && out.size() < keep) {
				out.push_back(q);
			}
		}
		return out;
	}

	double axisErrDeg(const RigidTransform& T, int axis) {
		if (rotationAngleDeg(T) < 1e-6) {
			return 0.0;
		}
		double ax[3];
		rotationAxis(T, ax);
		const double d = std::max(-1.0, std::min(1.0, std::fabs(ax[axis])));
		return std::acos(d) * 180.0 / kPi;
	}

	struct SynthRow {
		double angle = 0.0;
		double ratio = 1.0;
		const char* mode = "-";
		double got = 0.0;
		double angErr = 0.0;
		double axisErr = 0.0;
		double ovl = 0.0;
		double rmse = 0.0;
		std::size_t pairs = 0;
		int iters = 0;
		bool conv = false;
	};

	SynthRow synthProbe(const PointSet& src, int axis, double angleDeg, double ratio,
		const char* mode, double leaf, bool slab, const IcpOptions& base, double noise) {
		SynthRow row;
		row.angle = angleDeg;
		row.ratio = ratio;
		row.mode = mode;

		const RigidTransform R = axisRotation(axis, angleDeg);
		const PointD c = meanOf(src);
		RigidTransform truth = R;
		for (int i = 0; i < 3; ++i) {
			truth.t[i] = c[i] - (R.R[i][0] * c[0] + R.R[i][1] * c[1] + R.R[i][2] * c[2]);
		}

		PointSet dst = pct::applyTransform(src, truth);
		if (ratio < 1.0) {
			// 转台轴是 axis，遮挡方向应当是水平的那一根，所以不切转轴本身。
			dst = slab ? keepSlab(dst, ratio, (axis + 2) % 3)
			           : keepRandom(dst, ratio, 2024u);
		}

		if (noise > 0.0) {
			const double kTwoPi = 6.283185307179586;
			for (std::size_t k = 0; k < dst.size(); ++k) {
				for (std::size_t ch = 0; ch < 3; ++ch) {
					const std::size_t tag = k * 3 + ch;
					const double u1 = std::max(uni01(tag, 0x51ed270bu), 1e-300);
					const double u2 = uni01(tag, 0x9e3779b9u);
					const double r = std::sqrt(-2.0 * std::log(u1));
					dst[k][ch] += noise * r * std::cos(kTwoPi * u2);
				}
			}
		}

		IcpOptions opt = base;
		const IcpResult r = pct::icp(src, dst, RigidTransform{}, opt);
		row.got = rotationAngleDeg(r.T);
		row.angErr = rotErrorDeg(r.T, truth);
		row.axisErr = axisErrDeg(r.T, axis);
		row.rmse = r.rmse;
		row.pairs = r.pairs;
		row.iters = r.iterations;
		row.conv = r.converged;
		row.ovl = overlapRatio(src, dst, r.T, 3.0 * leaf);
		return row;
	}

	int synthMode(const SynthArgs& a) {
		Cloud raw;
		if (!loadCloud(a.file, raw, "src")) {
			return 1;
		}
		if (raw.size() < 100) {
			std::printf("点太少（< 100），对照没有意义\n");
			return 1;
		}

		const pct::Bounds b = raw.bounds();
		const double dx = b.max.x - b.min.x;
		const double dy = b.max.y - b.min.y;
		const double dz = b.max.z - b.min.z;
		const double diag = std::sqrt(dx * dx + dy * dy + dz * dz);
		const double leaf = (a.leaf > 0.0) ? a.leaf : diag / 200.0;
		const Cloud ds = pct::voxelDownsample(raw, static_cast<float>(leaf));
		const PointSet src = pct::toPointSet(ds);

		std::printf("\n对角线 %.3f   leaf = %.4f (%s)   体素后 %zu 点\n", diag, leaf,
			(a.leaf > 0.0) ? "手工 --leaf" : "自动 = 对角线/200", src.size());
		if (src.size() < 100) {
			std::printf("体素后点数过少 —— leaf 太大，取对角线/400 再试\n");
			return 1;
		}

		std::vector<double> angles;
		if (a.angle > 0.0) {
			angles.push_back(a.angle);
		}
		else {
			angles.push_back(15.0);
			angles.push_back(30.0);
			angles.push_back(45.0);
		}

		const double kRatio[] = { 1.0, 0.8, 0.5, 0.8, 0.5 };
		const char* kMode[] = { "-", "随机", "随机", "切片", "切片" };
		const bool kSlab[] = { false, false, false, true, true };
		const int kCond = 5;

		std::printf("\n== 真实几何合成对照：绕 %c 轴施加已知旋转，再按比例删点 ==\n",
			(a.axis == 0) ? 'x' : ((a.axis == 1) ? 'y' : 'z'));
		std::printf("初值一律为单位旋转；真值绕质心施加，包围盒不动\n");

		IcpOptions base;
		base.maxIterations = 60;
		base.trimRatio = (a.trim > 0.0 && a.trim < 1.0) ? a.trim : 0.0;
		base.trimMedianK = (a.trimMedian > 0.0) ? a.trimMedian : 0.0;
		base.trimWarmup = (a.trimWarmup > 0) ? a.trimWarmup : 0;
		base.pointToPlane = a.ptp;

		if (a.ptp) {
			std::printf("误差度量：点到面（dst 法线 k=%d），精修阶段才启用\n", base.normalK);
		}
		if (a.noise > 0.0) {
			std::printf("噪声：高斯 σ = %.4f（%.1f×leaf）\n", a.noise, a.noise / leaf);
		}
		if (base.trimRatio > 0.0) {
			std::printf("trim：每轮只保留距离最近的 %.0f%% 对应点（少于 %d 对时跳过）\n",
				base.trimRatio * 100.0, base.trimMinPairs);
		}
		if (base.trimMedianK > 0.0) {
			std::printf("trim（自适应）：每轮截在「距离中位数 %.1f 倍」（少于 %d 对时跳过）\n",
				base.trimMedianK, base.trimMinPairs);
		}
		std::printf("\n");
		std::printf("| 角度 | 保留 | 删法 | 还原角 | 角度误差 | 轴误差 | 重叠 | rmse | 对数 | 轮数 | conv | 判定 |\n");
		std::printf("|---:|---:|---|---:|---:|---:|---:|---:|---:|---:|:---:|---|\n");

		int total = 0;
		int pass = 0;
		for (std::size_t ai = 0; ai < angles.size(); ++ai) {
			const double ang = angles[ai];
			for (int k = 0; k < kCond; ++k) {
				const SynthRow row = synthProbe(src, a.axis, ang, kRatio[k], kMode[k], leaf,
					kSlab[k], base, a.noise);

				const bool hard = (kRatio[k] == 1.0) && (ang <= 30.0) && (a.noise <= 0.0);
				const bool ok = row.conv && row.angErr < 0.1 && row.axisErr < 1.0;
				const char* verdict = hard ? (ok ? "PASS" : "FAIL") : "OBSERVE";
				if (hard) {
					++total;
					if (ok) {
						++pass;
					}
				}

				std::printf("| %.0f° | %.0f%% | %s | %.3f° | %.4f° | %.1f° | %.1f%% | %.5f | %zu | %d | %s | %s |\n",
					row.angle, row.ratio * 100.0, row.mode, row.got, row.angErr,
					row.axisErr, row.ovl * 100.0, row.rmse, row.pairs, row.iters,
					row.conv ? "yes" : "no", verdict);
			}
		}

		std::printf("\n读法：\n");
		if (a.noise > 0.0) {
			std::printf("- 开了噪声，所以「保留 100%%」那几行不再是精度上限，"
				"它们量的是「噪声本身带来了多少偏」。\n");
		}
		else {
			std::printf("- 「保留 100%%」那几行是精度上限。它们若在 1e-3° 量级，"
				"说明实现本身没有系统偏置，\n  之后所有误差都只能来自丢点。\n");
		}
		std::printf("- 同一角度往下读：误差随保留比例下降而变大 ⇒ 丢点是唯一变量。\n");
		std::printf("- 「切片」明显比「随机」差 ⇒ 缺失集中在半片区域时对应关系被拉得更偏。\n");
		std::printf("  这正是真实转台扫描（自遮挡）的情形，也是 bunny 上约 3° 欠转的候选解释。\n");
		if (a.angle <= 0.0) {
			std::printf("- 45°/100%% 若不回真值，说明真实几何在这个角度上的收敛域比合成数据窄，\n");
			std::printf("  那是形状决定的（收敛域问题），与「偏 3°」（偏置问题）是两回事，别混。\n");
		}
		if (total == 0) {
			std::printf("\n本组无硬指标（开了噪声：不删点也不可能精确，断言不适用）\n");
			return 0;
		}
		std::printf("\n%d / %d 硬指标通过\n", pass, total);
		return (pass == total) ? 0 : 1;
	}

}  // namespace

int main(int argc, char** argv) {
	// --table：只输出 Markdown 表，不跑下面的断言
	if (argc >= 2 && std::strcmp(argv[1], "--table") == 0) {
		return tableMode();
	}

	if (argc >= 2 && std::strcmp(argv[1], "--synth") == 0) {
		if (argc < 3) {
			std::printf("用法: icp_check --synth file.ply [--leaf V] [--axis x|y|z] "
				"[--angle DEG] [--noise SIGMA] [--trim 0..1] [--trim-median K] "
				"[--trim-warmup N] [--ptp]\n");
			return 2;
		}
		SynthArgs sa;
		sa.file = argv[2];
		for (int i = 3; i < argc; ++i) {
			const char* k = argv[i];
			if (i + 1 < argc && std::strcmp(k, "--leaf") == 0) {
				sa.leaf = std::atof(argv[++i]);
			}
			else if (i + 1 < argc && std::strcmp(k, "--angle") == 0) {
				sa.angle = std::atof(argv[++i]);
			}
			else if (i + 1 < argc && std::strcmp(k, "--noise") == 0) {
				sa.noise = std::atof(argv[++i]);
			}
			else if (i + 1 < argc && std::strcmp(k, "--trim") == 0) {
				sa.trim = std::atof(argv[++i]);
			}
			else if (i + 1 < argc && std::strcmp(k, "--trim-median") == 0) {
				sa.trimMedian = std::atof(argv[++i]);
			}
			else if (i + 1 < argc && std::strcmp(k, "--trim-warmup") == 0) {
				sa.trimWarmup = std::atoi(argv[++i]);
			}
			else if (std::strcmp(k, "--ptp") == 0) {
				sa.ptp = true;
			}
			else if (i + 1 < argc && std::strcmp(k, "--axis") == 0) {
				const char c = argv[++i][0];
				sa.axis = (c == 'x' || c == 'X') ? 0 : ((c == 'z' || c == 'Z') ? 2 : 1);
			}
			else {
				std::printf("未知参数: %s\n", k);
				return 2;
			}
		}
		return synthMode(sa);
	}

	// --real A.ply B.ply [--leaf V] [--clip V] [--expect DEG] [--axis x|y|z] [--sweep]
	if (argc >= 2 && std::strcmp(argv[1], "--real") == 0) {
		if (argc < 4) {
			std::printf("用法: icp_check --real src.ply dst.ply "
				"[--leaf V] [--clip V] [--expect DEG] [--axis x|y|z] [--sweep] [--coarse]\n");
			return 2;
		}
		RealArgs ra;
		ra.a = argv[2];
		ra.b = argv[3];
		for (int i = 4; i < argc; ++i) {
			const char* k = argv[i];
			if (std::strcmp(k, "--sweep") == 0) {
				ra.sweep = true;
			}
			else if (std::strcmp(k, "--coarse") == 0) {
				ra.coarse = true;
			}
			else if (i + 1 < argc && std::strcmp(k, "--leaf") == 0) {
				ra.leaf = std::atof(argv[++i]);
			}
			else if (i + 1 < argc && std::strcmp(k, "--clip") == 0) {
				ra.clip = std::atof(argv[++i]);
			}
			else if (i + 1 < argc && std::strcmp(k, "--expect") == 0) {
				ra.expect = std::atof(argv[++i]);
			}
			else if (i + 1 < argc && std::strcmp(k, "--axis") == 0) {
				const char c = argv[++i][0];
				ra.axis = (c == 'x' || c == 'X') ? 0 : ((c == 'z' || c == 'Z') ? 2 : 1);
			}
			else {
				std::printf("未知参数: %s\n", k);
				return 2;
			}
		}
		return realMode(ra);
	}

	int total = 0;
	int pass = 0;

	const PointSet cloud = cubeSurface(800, 2.0, 2024u);
	const double t1[3] = { 0.8, -0.5, 0.3 };
	const RigidTransform truth = makeTransform(0.0, 0.0, 1.0, 20.0, t1);
	const PointSet dst = pct::applyTransform(cloud, truth);

	// ---------- 1) 初值能容忍多大误差 ----------
	std::printf("== ICP: 完全重叠 800 点，真值 = 绕 z 转 20 度 + 平移(0.8,-0.5,0.3) ==\n");
	const double residuals[4] = { 0.0, 15.0, 45.0, 90.0 };
	for (int c = 0; c < 4; ++c) {
		const double zero[3] = { 0.0, 0.0, 0.0 };
		const RigidTransform init = makeTransform(0.0, 0.0, 1.0, 20.0 - residuals[c], zero);
		const IcpResult r = pct::icp(cloud, dst, init);
		const double ang = rotErrorDeg(r.T, truth);
		const double dt = maxAbsT(r.T, truth);
		const double rmse = pct::rmseIndexed(cloud, dst, r.T);

		char name[64];
		std::snprintf(name, sizeof(name), "init residual %4.1f deg", residuals[c]);
		if (c <= 1) {
			// 0 度、15 度：在收敛域内，必须回到真值，容不得含糊。
			const bool ok = r.converged && ang < 1e-3 && dt < 1e-3;
			++total;
			if (ok) ++pass;
			line(name, ok ? "PASS" : "FAIL", r, ang, dt, rmse);
		}
		else {
			line(name, "LOCAL-MIN", r, ang, dt, rmse);
		}
	}

	// ---------- 2) 部分重叠 70% ----------
	std::printf("\n== ICP: dst 只保留 70%% 的点（重叠度不足）==\n");
	{
		const std::size_t keep = (cloud.size() * 7) / 10;
		const PointSet dstPart(dst.begin(), dst.begin() + static_cast<std::ptrdiff_t>(keep));
		// 初值给正确的旋转、平移给 0：只留「少了 30% 的点」这一个变量。
		const double zero[3] = { 0.0, 0.0, 0.0 };
		const RigidTransform init = makeTransform(0.0, 0.0, 1.0, 20.0, zero);
		const IcpResult r = pct::icp(cloud, dstPart, init);
		const double ang = rotErrorDeg(r.T, truth);
		const double dt = maxAbsT(r.T, truth);
		line("overlap 70%", "OBSERVE", r, ang, dt, r.rmse);
	}

	std::printf("\n== ICP: dst 混入 40 个远处野点 ==\n");
	{
		const double t2[3] = { 0.15, -0.1, 0.05 };
		const RigidTransform truth2 = makeTransform(0.2, 0.3, 0.9, 15.0, t2);
		PointSet dstOut = pct::applyTransform(cloud, truth2);
		std::mt19937 rng(777u);
		std::uniform_real_distribution<double> far(-4.0, 4.0);
		for (int i = 0; i < 40; ++i) {
			dstOut.push_back(PointD{ far(rng), far(rng), far(rng) });
		}

		const RigidTransform init;  // 单位变换：残差 15 度 + 平移

		{
			const IcpResult r = pct::icp(cloud, dstOut, init);
			line("outliers, no clip", "OBSERVE", r, rotErrorDeg(r.T, truth2),
				maxAbsT(r.T, truth2), r.rmse);
		}
		{
			IcpOptions o;
			o.maxCorrespondenceDistance = 1.2;
			const IcpResult r = pct::icp(cloud, dstOut, init, o);
			const double ang = rotErrorDeg(r.T, truth2);
			const double dt = maxAbsT(r.T, truth2);
			const bool ok = r.converged && ang < 0.5 && dt < 0.05;
			++total;
			if (ok) ++pass;
			line("outliers, clip 1.2", ok ? "PASS" : "FAIL", r, ang, dt, r.rmse);
		}
	}

	// ---------- 4) 收敛性：RMSE 必须单调不上升 ----------
	std::printf("\n== ICP: RMSE 序列 / 退化输入 ==\n");
	{
		const IcpResult r = pct::icp(cloud, dst, RigidTransform{});
		bool mono = r.history.size() >= 2;
		double worstRise = 0.0;
		for (std::size_t i = 1; i < r.history.size(); ++i) {
			const double rise = r.history[i] - r.history[i - 1];
			worstRise = std::max(worstRise, rise);
			if (rise > 1e-9) mono = false;
		}
		++total;
		if (mono) ++pass;
		std::printf("%-24s %-8s rounds=%2zu  rmse %.*e -> %.*e  max rise=%.1e\n",
			"rmse monotone", mono ? "PASS" : "FAIL", r.history.size(),
			r.history.empty() ? 0 : 2, r.history.empty() ? 0.0 : r.history.front(),
			r.history.empty() ? 0 : 2, r.history.empty() ? 0.0 : r.history.back(),
			worstRise);
	}
	{
		const IcpResult r = pct::icp(PointSet{}, dst, RigidTransform{});
		// 提前返回的路径也要满足「没有对应点 ⇒ finalRmse 是 NaN」这个约定
		const bool ok = (r.iterations == 0) && !r.converged && isIdentity(r.T) &&
			(r.finalPairs == 0) && std::isnan(r.finalRmse);
		++total;
		if (ok) ++pass;
		std::printf("%-24s %-8s iterations=0  finalPairs=0  finalRmse=nan? %s\n", "empty src",
			ok ? "PASS" : "FAIL", std::isnan(r.finalRmse) ? "yes" : "no");
	}
	{
		const PointSet two(cloud.begin(), cloud.begin() + 2);
		const IcpResult r = pct::icp(two, dst, RigidTransform{});
		const bool ok = (r.iterations == 0) && !r.converged && isIdentity(r.T) &&
			(r.finalPairs == 0) && std::isnan(r.finalRmse);
		++total;
		if (ok) ++pass;
		std::printf("%-24s %-8s iterations=0  finalPairs=0  finalRmse=nan? %s\n",
			"too few points (2)", ok ? "PASS" : "FAIL",
			std::isnan(r.finalRmse) ? "yes" : "no");
	}

	// ---- finalRmse / finalPairs：按最终 T 重算的那个误差 ----
	{
		const IcpResult r = pct::icp(cloud, cloud, RigidTransform{});
		// 数值上经过一次 Kabsch 会有 1e-16 量级的舍入，不能要求严格等于 0
		const bool ok = (r.finalPairs == cloud.size()) && (r.finalRmse < 1e-12);
		++total;
		if (ok) ++pass;
		std::printf("%-24s %-8s finalPairs=%zu/%zu  finalRmse=%.1e\n",
			"final: identical", ok ? "PASS" : "FAIL", r.finalPairs, cloud.size(),
			r.finalRmse);
	}
	{
		// 与独立计算比对：用最终 T 变换 src，再逐个查 dst 树
		IcpOptions o;
		o.maxIterations = 30;
		const IcpResult r = pct::icp(cloud, dst, RigidTransform{}, o);
		const PointSet moved = pct::applyTransform(cloud, r.T);
		Cloud target;
		target.reserve(dst.size());
		for (const PointD& q : dst) {
			target.push(Point{ static_cast<float>(q[0]), static_cast<float>(q[1]),
				static_cast<float>(q[2]) });
		}
		const KdTree tree(target);
		double sum = 0.0;
		std::size_t cnt = 0;
		for (const PointD& p : moved) {
			const Point qf{ static_cast<float>(p[0]), static_cast<float>(p[1]),
				static_cast<float>(p[2]) };
			const std::vector<std::size_t> idx = tree.knn(qf, 1);
			if (idx.empty()) continue;
			sum += pct::squaredDist(p, dst[idx[0]]);
			cnt++;
		}
		const double ref = (cnt > 0) ? std::sqrt(sum / static_cast<double>(cnt)) : -1.0;
		const bool ok = (cnt == r.finalPairs) && (std::fabs(ref - r.finalRmse) < 1e-12);
		++total;
		if (ok) ++pass;
		std::printf("%-24s %-8s ref=%.6f  finalRmse=%.6f  pairs %zu/%zu\n",
			"final: matches recompute", ok ? "PASS" : "FAIL", ref, r.finalRmse, cnt,
			r.finalPairs);
	}
	{
		// trim 开着时 iter 的 pairs 是子集、final 的 pairs 是全量 —— 必须能看出差别。
		// 用一份距离全为 0 的网格：按固定比例 0.5 截断，最终仍是全部 100 对。
		PointSet grid;
		for (int i = 0; i < 10; ++i) {
			for (int j = 0; j < 10; ++j) {
				PointD p{ 0.0, 0.0, 0.0 };
				p[0] = i * 0.1;
				p[1] = j * 0.1;
				grid.push_back(p);
			}
		}
		IcpOptions o;
		o.maxIterations = 10;
		o.trimRatio = 0.5;
		const IcpResult r = pct::icp(grid, grid, RigidTransform{}, o);
		const bool ok = (r.pairs > 0) && (r.pairs < grid.size()) &&
			(r.finalPairs == grid.size());
		++total;
		if (ok) ++pass;
		std::printf("%-24s %-8s iter_pairs=%zu  final_pairs=%zu / %zu\n",
			"final: trim subset", ok ? "PASS" : "FAIL", r.pairs, r.finalPairs,
			grid.size());
	}
	{
		// 阈值把所有对应点都滤掉：finalPairs=0 且 finalRmse 必须是 NaN，不能是 0
		IcpOptions o;
		o.maxCorrespondenceDistance = 1e-9;
		o.maxIterations = 5;
		const IcpResult r = pct::icp(cloud, dst, RigidTransform{}, o);
		const bool ok = (r.finalPairs == 0) && std::isnan(r.finalRmse);
		++total;
		if (ok) ++pass;
		std::printf("%-24s %-8s finalPairs=%zu  finalRmse=nan? %s\n",
			"final: all clipped", ok ? "PASS" : "FAIL", r.finalPairs,
			std::isnan(r.finalRmse) ? "yes" : "no");
	}

	std::printf("\n%d / %d passed\n", pass, total);
	return (pass == total) ? 0 : 1;
}
