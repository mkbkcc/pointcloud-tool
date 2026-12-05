#include <pct/register.h>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <limits>

namespace pct {

	double det3(const double M[3][3]) {
		return M[0][0] * (M[1][1] * M[2][2] - M[1][2] * M[2][1]) -
			M[0][1] * (M[1][0] * M[2][2] - M[1][2] * M[2][0]) +
			M[0][2] * (M[1][0] * M[2][1] - M[1][1] * M[2][0]);
	}

	Svd3 svd3(const double M[3][3]) {
		Svd3 out;
		double W[3][3], Vc[3][3];
		for (std::size_t i = 0; i < 3; i++) {
			for (std::size_t j = 0; j < 3; j++) {
				W[i][j] = M[i][j];
				Vc[i][j] = (j == i) ? 1.0 : 0.0;
			}
		}
		auto Dot = [](const double W[3][3], int p, int q) -> double {
			return W[0][p] * W[0][q] + W[1][p] * W[1][q] + W[2][p] * W[2][q];
			};
		for (int iter = 0; iter < 30; iter++) {
			double len[3];
			for (std::size_t i = 0; i < 3; i++) {
				len[i] = std::sqrt(W[0][i] * W[0][i] + W[1][i] * W[1][i] + W[2][i] * W[2][i]);
			}
			double maxLen = len[0];
			if (len[1] > maxLen) maxLen = len[1];
			if (len[2] > maxLen) maxLen = len[2];
			int p = 0, q = 1;
			double maxRel = -1e18;
			for (int a = 0; a < 3; a++) {
				for (int b = a + 1; b < 3; b++) {
					double rel = 0.0;
					if (len[a] > 1e-12 * maxLen && len[b] > 1e-12 * maxLen) {
						rel = std::fabs(Dot(W, a, b)) / (len[a] * len[b]);
					}
					if (maxRel < rel) {
						maxRel = rel;
						p = a;
						q = b;
					}
				}
			}
			if (maxRel < 1e-15)break;
			double alpha = Dot(W, p, p);
			double beta = Dot(W, q, q);
			double gamma = Dot(W, p, q);
			double tau = (beta - alpha) / (2 * gamma);
			const double t = ((tau >= 0.0) ? 1.0 : -1.0) / (std::fabs(tau) + std::sqrt(tau * tau + 1.0));
			const double c = 1.0 / std::sqrt(t * t + 1.0);
			const double s = t * c;
			for (int i = 0; i < 3; i++) {
				const double wp = W[i][p], wq = W[i][q];
				W[i][p] = c * wp - s * wq;
				W[i][q] = s * wp + c * wq;
			}
			for (int i = 0; i < 3; i++) {
				const double vp = Vc[i][p], vq = Vc[i][q];
				Vc[i][p] = c * vp - s * vq;
				Vc[i][q] = s * vp + c * vq;
			}
		}
		double sval[3];
		for (int i = 0; i < 3; i++) {
			sval[i] = std::sqrt(Dot(W, i, i));
		}
		int order[3] = { 0, 1, 2 };
		for (int i = 0; i < 3; ++i) {
			for (int j = i + 1; j < 3; ++j) {
				if (sval[order[j]] > sval[order[i]]) {
					std::swap(order[i], order[j]);
				}
			}
		}
		for (int i = 0; i < 3; i++) {
			const int k = order[i];
			out.S[i] = sval[k];
			for (int j = 0; j < 3; j++) {
				out.V[j][i] = Vc[j][k];
				out.U[j][i] = (sval[k] > 0.0) ? W[j][k] / sval[k] : 0.0;
			}
		}
		// 奇异值接近 0 时 U 对应的列会是零向量，或由除以极小的奇异值放大的噪声。
		// 按奇异值判定（而不是按列长度）才能把这两种情况都拦住：
		// 只要 S[k] <= tiny，就把第 k 列补成与已有列正交的单位向量，
		// 这样 R^T R = I、det(R) = 1 才有保证。
		const double tiny = (out.S[0] > 0.0) ? 1e-12 * out.S[0] : 0.0;
		if (out.S[0] <= tiny) {
			for (int i = 0; i < 3; i++) {
				for (int j = 0; j < 3; j++) {
					out.U[i][j] = (i == j) ? 1.0 : 0.0;
				}
			}
		}
		else {
			if (out.S[1] <= tiny) {
				// 秩 1：挑一根与第 0 列最不平行的坐标轴，去掉它在第 0 列上的分量
				int k = 0;
				double bestAbs = std::fabs(out.U[0][0]);
				if (std::fabs(out.U[1][0]) < bestAbs) {
					bestAbs = std::fabs(out.U[1][0]);
					k = 1;
				}
				if (std::fabs(out.U[2][0]) < bestAbs) {
					k = 2;
				}
				double e[3] = { 0.0, 0.0, 0.0 };
				e[k] = 1.0;
				const double proj = e[0] * out.U[0][0] + e[1] * out.U[1][0] + e[2] * out.U[2][0];
				double v[3] = { e[0] - proj * out.U[0][0], e[1] - proj * out.U[1][0],
					e[2] - proj * out.U[2][0] };
				const double len = std::sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2]);
				for (int i = 0; i < 3; i++) {
					out.U[i][1] = (len > 0.0) ? v[i] / len : 0.0;
				}
			}
			if (out.S[2] <= tiny) {
				out.U[0][2] = out.U[1][0] * out.U[2][1] - out.U[2][0] * out.U[1][1];
				out.U[1][2] = out.U[2][0] * out.U[0][1] - out.U[0][0] * out.U[2][1];
				out.U[2][2] = out.U[0][0] * out.U[1][1] - out.U[1][0] * out.U[0][1];
			}
		}

		return out;
	}

	bool solveRigidTransform(const PointSet& src, const PointSet& dst, RigidTransform& out) {
		if (src.size() != dst.size() || src.size() < 3) {
			return false;
		}
		RigidTransform T;

		PointD c_src = { 0.0, 0.0, 0.0 }, c_dst = { 0.0, 0.0, 0.0 };
		std::size_t n = src.size();
		for (const PointD& p : src) {
			c_src[0] += p[0];
			c_src[1] += p[1];
			c_src[2] += p[2];
		}
		for (const PointD& p : dst) {
			c_dst[0] += p[0];
			c_dst[1] += p[1];
			c_dst[2] += p[2];
		}
		c_src[0] = (c_src[0] / n);
		c_src[1] = (c_src[1] / n);
		c_src[2] = (c_src[2] / n);
		c_dst[0] = (c_dst[0] / n);
		c_dst[1] = (c_dst[1] / n);
		c_dst[2] = (c_dst[2] / n);
		double H[3][3] = { {0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}, {0.0, 0.0, 0.0} };
		for (std::size_t i = 0; i < n; i++) {
			for (std::size_t a = 0; a < 3; a++) {
				for (std::size_t b = 0; b < 3; b++) {
					H[a][b] += (src[i][a] - c_src[a]) * (dst[i][b] - c_dst[b]);
				}
			}
		}
		const Svd3 s = svd3(H);
		for (std::size_t a = 0; a < 3; a++) {
			for (std::size_t b = 0; b < 3; b++) {
				T.R[a][b] = s.V[a][0] * s.U[b][0] + s.V[a][1] * s.U[b][1] + s.V[a][2] * s.U[b][2];
			}
		}
		if (det3(T.R) < 0) {
			for (std::size_t a = 0; a < 3; a++) {
				for (std::size_t b = 0; b < 3; b++) {
					T.R[a][b] = s.V[a][0] * s.U[b][0] + s.V[a][1] * s.U[b][1] - s.V[a][2] * s.U[b][2];
				}
			}
		}
		for (std::size_t i = 0; i < 3; i++) {
			T.t[i] = c_dst[i] - (T.R[i][0] * c_src[0] + T.R[i][1] * c_src[1] + T.R[i][2] * c_src[2]);
		}
		out = T;
		return true;
	}

	PointSet applyTransform(const PointSet& src, const RigidTransform& T) {
		PointSet out;
		out.reserve(src.size());
		for (const PointD& p : src) {
			PointD q{ 0.0, 0.0, 0.0 };
			for (int i = 0; i < 3; ++i) {
				q[i] = T.R[i][0] * p[0] + T.R[i][1] * p[1] + T.R[i][2] * p[2] + T.t[i];
			}
			out.push_back(q);
		}
		return out;
	}

	double rmseIndexed(const PointSet& src, const PointSet& dst, const RigidTransform& T) {
		const std::size_t n = src.size();
		if (n == 0 || n != dst.size()) {
			// 返回 NaN：空输入或数量不匹配时，"0 误差" 和 "没算" 必须是两回事
			return std::numeric_limits<double>::quiet_NaN();
		}
		double sum = 0.0;
		for (std::size_t i = 0; i < n; ++i) {
			double d2 = 0.0;
			for (int k = 0; k < 3; ++k) {
				const double moved = T.R[k][0] * src[i][0] + T.R[k][1] * src[i][1] +
					T.R[k][2] * src[i][2] + T.t[k];
				const double d = moved - dst[i][k];
				d2 += d * d;
			}
			sum += d2;
		}
		return std::sqrt(sum / static_cast<double>(n));
	}

	PointSet toPointSet(const Cloud& cloud) {
		PointSet out;
		out.reserve(cloud.size());
		for (const Point& p : cloud.points()) {
			out.push_back(PointD{ static_cast<double>(p.x), static_cast<double>(p.y),
								 static_cast<double>(p.z) });
		}
		return out;
	}

}  // namespace pct
