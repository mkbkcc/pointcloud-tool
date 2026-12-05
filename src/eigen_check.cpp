// 特征分解的自验：这一块不需要任何外部真值。

#include <pct/eigen.h>

#include <algorithm>
#include <cmath>
#include <cstdio>

namespace {

float comp(const pct::Point& v, int i) {
	return (i == 0) ? v.x : (i == 1) ? v.y : v.z;
}

float dot3(const pct::Point& a, const pct::Point& b) {
	return a.x * b.x + a.y * b.y + a.z * b.z;
}

float length3(const pct::Point& v) {
	return std::sqrt(dot3(v, v));
}

// |A·v − λ·v|
float residual(const pct::Mat3& A, const pct::Point& v, float lambda) {
	float sum = 0.0f;
	for (int i = 0; i < 3; ++i) {
		const float av = A.m[i][0] * v.x + A.m[i][1] * v.y + A.m[i][2] * v.z;
		const float d = av - lambda * comp(v, i);
		sum += d * d;
	}
	return std::sqrt(sum);
}

// want 为 nullptr 时只验残差与正交性，不比对具体特征值。
bool checkCase(const char* name, const pct::Mat3& A, const float* want) {
	const pct::Eigen3 e = pct::jacobiEigen(A);

	float maxRes = 0.0f;
	float maxNorm = 0.0f;
	float maxOrtho = 0.0f;
	for (int i = 0; i < 3; ++i) {
		maxRes = (std::max)(maxRes, residual(A, e.vec[i], e.val[i]));
		maxNorm = (std::max)(maxNorm, std::fabs(length3(e.vec[i]) - 1.0f));
		for (int j = i + 1; j < 3; ++j) {
			maxOrtho = (std::max)(maxOrtho, std::fabs(dot3(e.vec[i], e.vec[j])));
		}
	}

	bool ok = (maxRes < 1e-4f) && (maxNorm < 1e-4f) && (maxOrtho < 1e-4f);
	if (want != nullptr) {
		for (int i = 0; i < 3; ++i) {
			if (std::fabs(e.val[i] - want[i]) > 1e-3f) ok = false;
		}
	}

	std::printf("%-18s %s  residual=%.2e  |v|-1=%.2e  ortho=%.2e  val=(%8.4f %8.4f %8.4f)\n",
	            name, ok ? "PASS" : "FAIL",
	            static_cast<double>(maxRes), static_cast<double>(maxNorm),
	            static_cast<double>(maxOrtho),
	            static_cast<double>(e.val[0]), static_cast<double>(e.val[1]),
	            static_cast<double>(e.val[2]));
	return ok;
}

}  // namespace

int main() {
	int fails = 0;

	{
		pct::Mat3 A;
		A.m[0][0] = 3.0f;
		A.m[1][1] = 1.0f;
		A.m[2][2] = 2.0f;
		const float want[3] = {1.0f, 2.0f, 3.0f};
		if (!checkCase("diag(3,1,2)", A, want)) ++fails;
	}

	{
		pct::Mat3 A;
		const float ang = 0.5235987756f;  // 30°
		const float c = std::cos(ang);
		const float s = std::sin(ang);
		const float R[3][3] = {{c, -s, 0.0f}, {s, c, 0.0f}, {0.0f, 0.0f, 1.0f}};
		const float D[3] = {1.0f, 2.0f, 3.0f};
		for (int i = 0; i < 3; ++i) {
			for (int j = 0; j < 3; ++j) {
				float sum = 0.0f;
				for (int k = 0; k < 3; ++k) {
					sum += R[i][k] * D[k] * R[j][k];
				}
				A.m[i][j] = sum;
			}
		}
		const float want[3] = {1.0f, 2.0f, 3.0f};
		if (!checkCase("R*diag*R^T", A, want)) ++fails;
	}

	// 3) 全 1 阵：特征值 3,0,0（三个方向里只有 (1,1,1) 方向有方差）。
	{
		pct::Mat3 A;
		for (int i = 0; i < 3; ++i) {
			for (int j = 0; j < 3; ++j) {
				A.m[i][j] = 1.0f;
			}
		}
		const float want[3] = {0.0f, 0.0f, 3.0f};
		if (!checkCase("ones", A, want)) ++fails;
	}

	{
		pct::Mat3 A;
		A.m[0][0] = 4.0f;  A.m[0][1] = 1.0f;  A.m[0][2] = 0.5f;
		A.m[1][0] = 1.0f;  A.m[1][1] = 3.0f;  A.m[1][2] = 0.2f;
		A.m[2][0] = 0.5f;  A.m[2][1] = 0.2f;  A.m[2][2] = 1.0f;
		if (!checkCase("arbitrary sym", A, nullptr)) ++fails;
	}

	std::printf("\n%d / 4 passed\n", 4 - fails);
	return (fails == 0) ? 0 : 1;
}
