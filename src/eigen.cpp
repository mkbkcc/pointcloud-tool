#include <pct/eigen.h>

#include <cmath>
#include <utility>

namespace pct {

	Eigen3 jacobiEigen(const Mat3& A) {
		// 工作副本。旋转会不断改写它，输入 A 保持只读。
		float a[3][3];
		for (int i = 0; i < 3; ++i) {
			for (int j = 0; j < 3; ++j) {
				a[i][j] = A.m[i][j];
			}
		}
		// v 累积所有旋转的乘积，最后它的第 k 列就是第 k 个特征向量
		float v[3][3] = { {1.0f, 0.0f, 0.0f},
						 {0.0f, 1.0f, 0.0f},
						 {0.0f, 0.0f, 1.0f} };

		for (int sweep = 0; sweep < 50; ++sweep) {
			int p = 0, q = 1;
			float maxOff = std::fabs(a[0][1]);
			if (std::fabs(a[0][2]) > maxOff) { p = 0; q = 2; maxOff = std::fabs(a[0][2]); }
			if (std::fabs(a[1][2]) > maxOff) { p = 1; q = 2; maxOff = std::fabs(a[1][2]); }
			if (maxOff < 1e-9f) break;   // 已经是对角阵，收敛了
			const float theta = (a[q][q] - a[p][p]) / (2.0f * a[p][q]);
			const float t = ((theta >= 0.0f) ? 1.0f : -1.0f)
				/ (std::fabs(theta) + std::sqrt(theta * theta + 1.0f));
			const float c = 1.0f / std::sqrt(t * t + 1.0f);
			const float s = t * c;
			const float apq = a[p][q];
			const float app = a[p][p];
			const float aqq = a[q][q];

			for (int r = 0; r < 3; ++r) {
				if (r == p || r == q) continue;
				const float arp = a[r][p];
				const float arq = a[r][q];
				a[r][p] = c * arp - s * arq;
				a[r][q] = s * arp + c * arq;
				a[p][r] = a[r][p];   // 对称，转置位置同步
				a[q][r] = a[r][q];
			}
			a[p][p] = c * c * app - 2.0f * s * c * apq + s * s * aqq;
			a[q][q] = s * s * app + 2.0f * s * c * apq + c * c * aqq;
			a[p][q] = a[q][p] = 0.0f;

			for (int r = 0; r < 3; ++r) {
				const float vrp = v[r][p];
				const float vrq = v[r][q];
				v[r][p] = c * vrp - s * vrq;
				v[r][q] = s * vrp + c * vrq;
			}
		}
		int order[3] = {0, 1, 2};
		for (int i = 0; i < 3; ++i) {
			for (int j = i + 1; j < 3; ++j) {
				if (a[order[j]][order[j]] < a[order[i]][order[i]]) {
					std::swap(order[i], order[j]);
				}
			}
		}

		Eigen3 out;
		for (int i = 0; i < 3; ++i) {
			const int k = order[i];
			out.val[i] = a[k][k];
			// v 的第 k 列，别写成第 k 行
			out.vec[i] = Point{ v[0][k], v[1][k], v[2][k] };
		}
		return out;
	}

}  // namespace pct
