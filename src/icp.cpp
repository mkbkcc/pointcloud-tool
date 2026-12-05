#include <pct/icp.h>

#include <pct/cloud.h>
#include <pct/kdtree.h>
#include <pct/normal.h>

#include <cmath>
#include <cstddef>
#include <algorithm>
#include <limits>
#include <vector>

namespace pct {

	namespace {

		bool solve6(double A[6][6], double b[6], double x[6]) {
			const int n = 6;
			for (int col = 0; col < n; ++col) {
				int piv = col;
				double best = std::fabs(A[col][col]);
				for (int r = col + 1; r < n; ++r) {
					if (std::fabs(A[r][col]) > best) {
						best = std::fabs(A[r][col]);
						piv = r;
					}
				}
				if (best < 1e-12) {
					return false;
				}
				if (piv != col) {
					for (int c = 0; c < n; ++c) {
						std::swap(A[col][c], A[piv][c]);
					}
					std::swap(b[col], b[piv]);
				}
				const double d = A[col][col];
				for (int c = col; c < n; ++c) {
					A[col][c] /= d;
				}
				b[col] /= d;
				for (int r = 0; r < n; ++r) {
					if (r == col) {
						continue;
					}
					const double f = A[r][col];
					if (f == 0.0) {
						continue;
					}
					for (int c = col; c < n; ++c) {
						A[r][c] -= f * A[col][c];
					}
					b[r] -= f * b[col];
				}
			}
			for (int i = 0; i < n; ++i) {
				x[i] = b[i];
			}
			return true;
		}

		void expSo3(const double w[3], double R[3][3]) {
			const double th = std::sqrt(w[0] * w[0] + w[1] * w[1] + w[2] * w[2]);
			if (th < 1e-12) {
				R[0][0] = 1.0;  R[0][1] = -w[2]; R[0][2] = w[1];
				R[1][0] = w[2]; R[1][1] = 1.0;   R[1][2] = -w[0];
				R[2][0] = -w[1]; R[2][1] = w[0]; R[2][2] = 1.0;
				return;
			}
			const double ax = w[0] / th;
			const double ay = w[1] / th;
			const double az = w[2] / th;
			const double c = std::cos(th);
			const double s = std::sin(th);
			const double v = 1.0 - c;
			R[0][0] = c + ax * ax * v;
			R[0][1] = ax * ay * v - az * s;
			R[0][2] = ax * az * v + ay * s;
			R[1][0] = ay * ax * v + az * s;
			R[1][1] = c + ay * ay * v;
			R[1][2] = ay * az * v - ax * s;
			R[2][0] = az * ax * v - ay * s;
			R[2][1] = az * ay * v + ax * s;
			R[2][2] = c + az * az * v;
		}

	}  // namespace

	RigidTransform compose(const RigidTransform& a, const RigidTransform& b) {
		RigidTransform out;
		for (int i = 0; i < 3; ++i) {
			for (int j = 0; j < 3; ++j) {
				out.R[i][j] = a.R[i][0] * b.R[0][j] + a.R[i][1] * b.R[1][j] + a.R[i][2] * b.R[2][j];
			}
			out.t[i] = a.R[i][0] * b.t[0] + a.R[i][1] * b.t[1] + a.R[i][2] * b.t[2] + a.t[i];
		}
		return out;
	}

	double squaredDist(const PointD& a, const PointD& b) {
		const double dx = a[0] - b[0];
		const double dy = a[1] - b[1];
		const double dz = a[2] - b[2];
		return dx * dx + dy * dy + dz * dz;
	}

	IcpResult icp(const PointSet& src, const PointSet& dst, const RigidTransform& init,
		const IcpOptions& opt) {
		IcpResult out;
		out.T = init;

		if (src.size() < 3 || dst.size() < 3) {
			return out;
		}
		// 树只用来找下标，坐标仍从 dst 取 double
		Cloud dstCloud;
		dstCloud.reserve(dst.size());
		for (const PointD& q : dst) {
			dstCloud.push(Point{ static_cast<float>(q[0]), static_cast<float>(q[1]), static_cast<float>(q[2]) });
		}
		const KdTree tree(dstCloud);

		// 点到面用的法线，循环外算一次
		std::vector<NormalEstimate> normals;
		if (opt.pointToPlane) {
			normals = estimateNormals(dstCloud, tree, static_cast<std::size_t>(opt.normalK));
		}

		// trimming = 已经进入精修阶段（第二段）
		const bool wantTrim =
			(opt.trimRatio > 0.0 && opt.trimRatio < 1.0) || (opt.trimMedianK > 0.0);
		const bool wantFine = wantTrim || opt.pointToPlane;
		bool trimming = (opt.trimWarmup <= 0);

		for (int iter = 0; iter < opt.maxIterations; iter++) {
			if (!trimming && iter >= opt.trimWarmup) {
				trimming = true;
			}
			// 步骤 1：用上一轮的结果去和 dst 找对应
			const PointSet current = applyTransform(src, out.T);

			// 1) 最近邻 + 距离阈值
			PointSet pairSrc;
			PointSet pairDst;
			std::vector<std::size_t> pairIdx;   // 配到的 dst 下标（点到面查法线用）
			pairSrc.reserve(current.size());
			pairDst.reserve(current.size());
			pairIdx.reserve(current.size());
			const double maxDist = opt.maxCorrespondenceDistance;
			const double maxDist2 = maxDist * maxDist;
			for (const PointD& p : current) {
				const Point qf{ static_cast<float>(p[0]), static_cast<float>(p[1]), static_cast<float>(p[2]) };
				const std::vector<std::size_t> idx = tree.knn(qf, 1);
				if (idx.empty()) {
					continue;
				}
				const std::size_t j = idx[0];
				const double d2 = squaredDist(p, dst[j]);
				if (maxDist2 > 0.0 && d2 > maxDist2) {
					continue;
				}
				pairSrc.push_back(p);
				pairDst.push_back(dst[j]);
				pairIdx.push_back(j);
			}
			if (pairSrc.size() < 3) {
				break;
			}

			// 2) 可选：按距离截断对应点（全序排序，保证跨 STL 结果一致）
			const bool byRatio = (opt.trimRatio > 0.0 && opt.trimRatio < 1.0);
			const bool byMedian = (opt.trimMedianK > 0.0);
			if (trimming && wantTrim &&
				pairSrc.size() >= static_cast<std::size_t>(opt.trimMinPairs)) {
				std::vector<double> d2(pairSrc.size());
				for (std::size_t k = 0; k < pairSrc.size(); ++k) {
					d2[k] = squaredDist(pairSrc[k], pairDst[k]);
				}
				std::vector<std::size_t> order(pairSrc.size());
				for (std::size_t k = 0; k < order.size(); ++k) {
					order[k] = k;
				}
				std::sort(order.begin(), order.end(),
					[&d2](std::size_t a, std::size_t b) {
						return (d2[a] != d2[b]) ? (d2[a] < d2[b]) : (a < b);
					});

				std::size_t keepN = order.size();
				if (byMedian) {
					const double m2 = d2[order[order.size() / 2]];
					const double thr2 = opt.trimMedianK * opt.trimMedianK * m2;
					// 二分找第一个超过阈值的位置（d2 沿 order 单调不减）。
					std::size_t lo = 0;
					std::size_t hi = order.size();
					while (lo < hi) {
						const std::size_t mid = lo + (hi - lo) / 2;
						if (d2[order[mid]] <= thr2) {
							lo = mid + 1;
						}
						else {
							hi = mid;
						}
					}
					keepN = lo;
				}
				if (byRatio) {
					const std::size_t byFixed = static_cast<std::size_t>(
						static_cast<double>(pairSrc.size()) * opt.trimRatio);
					if (byFixed < keepN) {
						keepN = byFixed;
					}
				}
				if (keepN < 3) {
					keepN = 3;   // Kabsch 至少要 3 对，否则解不出唯一旋转
				}
				order.resize(keepN);

				PointSet ts;
				PointSet td;
				std::vector<std::size_t> ti;
				ts.reserve(keepN);
				td.reserve(keepN);
				ti.reserve(keepN);
				for (std::size_t k : order) {
					ts.push_back(pairSrc[k]);
					td.push_back(pairDst[k]);
					ti.push_back(pairIdx[k]);
				}
				pairSrc.swap(ts);
				pairDst.swap(td);
				pairIdx.swap(ti);
			}

			// 3) 解本轮增量：点到面 6x6，秩亏或未进精修段时回退到 Kabsch
			RigidTransform step;
			bool stepOk = false;

			if (opt.pointToPlane && trimming &&
				pairSrc.size() >= 6 && normals.size() == dst.size()) {
				double A[6][6] = {};
				double rhs[6] = {};
				for (std::size_t k = 0; k < pairSrc.size(); ++k) {
					const PointD& p = pairSrc[k];
					const PointD& q = pairDst[k];
					// 法线存的是 float 的 Point（点云类型），这里转成 double 参与计算。
					const Point nf = normals[pairIdx[k]].direction;
					const double nx = static_cast<double>(nf.x);
					const double ny = static_cast<double>(nf.y);
					const double nz = static_cast<double>(nf.z);
					const double row[6] = {
						nx, ny, nz,
						p[1] * nz - p[2] * ny,
						p[2] * nx - p[0] * nz,
						p[0] * ny - p[1] * nx};
					const double r = nx * (q[0] - p[0]) + ny * (q[1] - p[1]) + nz * (q[2] - p[2]);
					for (int i = 0; i < 6; ++i) {
						rhs[i] += row[i] * r;
						for (int jj = 0; jj < 6; ++jj) {
							A[i][jj] += row[i] * row[jj];
						}
					}
				}
				double tr = 0.0;
				for (int i = 0; i < 6; ++i) {
					tr += A[i][i];
				}
				const double lam = 1e-6 * tr + 1e-12;
				for (int i = 0; i < 6; ++i) {
					A[i][i] += lam;
				}
				double sol[6];
				if (solve6(A, rhs, sol)) {
					step.t[0] = sol[0];
					step.t[1] = sol[1];
					step.t[2] = sol[2];
					expSo3(&sol[3], step.R);
					stepOk = true;
				}
			}

			if (!stepOk) {
				if (!solveRigidTransform(pairSrc, pairDst, step)) {
					break;   // 对应点集无效，这一轮不产生有效增量
				}
			}

			// 4) 左乘累积：增量作用在当前结果上
			out.T = compose(step, out.T);
			out.pairs = pairSrc.size();
			// 5) 本轮 rmse：这批对应点是在本步之前匹配的，
			//    所以它描述的是「上一步的 T 下的代价」，也是收敛判据用的量
			double sum2 = 0.0;
			for (std::size_t k = 0; k < pairSrc.size(); k++) {
				sum2 += squaredDist(pairSrc[k], pairDst[k]);
			}
			out.rmse = std::sqrt(sum2 / static_cast<double>(pairSrc.size()));
			out.history.push_back(out.rmse);
			out.iterations++;
			// 6) 收敛判定。第一段收敛时不退出，切到精修段再跑一段
			if (out.history.size() >= 2) {
				if (std::fabs(out.rmse - out.history[out.history.size() - 2]) < opt.tolerance) {
					if (!trimming && wantFine) {
						trimming = true;
					}
					else {
						out.converged = true;
						break;
					}
				}
			}
		}

		// 循环里的 rmse 对应的是「上一步之前」的对应点，不能直接当最终质量指标。
		// 这里按最终 T 重新匹配一次，给出与返回的 T 同一状态的误差。
		{
			const PointSet cur = applyTransform(src, out.T);
			const double md2 = opt.maxCorrespondenceDistance * opt.maxCorrespondenceDistance;
			double sum = 0.0;
			std::size_t cnt = 0;
			for (const PointD& p : cur) {
				const Point qf{ static_cast<float>(p[0]), static_cast<float>(p[1]),
					static_cast<float>(p[2]) };
				const std::vector<std::size_t> idx = tree.knn(qf, 1);
				if (idx.empty()) {
					continue;
				}
				const double d2 = squaredDist(p, dst[idx[0]]);
				if (md2 > 0.0 && d2 > md2) {
					continue;
				}
				sum += d2;
				cnt++;
			}
			out.finalPairs = cnt;
			// 一对有效对应都没有时返回 NaN：0.0 会被读成「零误差」
			out.finalRmse = (cnt > 0) ? std::sqrt(sum / static_cast<double>(cnt))
				: std::numeric_limits<double>::quiet_NaN();
		}

		return out;
	}

}  // namespace pct
