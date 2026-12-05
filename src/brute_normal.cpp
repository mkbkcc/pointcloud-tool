// 暴力法求"最薄的方向"，用来验证 jacobiEigen 到底算出了什么。

#include <pct/cloud.h>
#include <pct/eigen.h>
#include <pct/kdtree.h>
#include <pct/ply_reader.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <exception>
#include <string>
#include <vector>

namespace {

constexpr float kPi = 3.14159265f;

float dot(const pct::Point& a, const pct::Point& b) {
	return a.x * b.x + a.y * b.y + a.z * b.z;
}

std::vector<pct::Point> sphereDirections(int n) {
	std::vector<pct::Point> dirs;
	dirs.reserve(static_cast<std::size_t>(n));
	const float golden = kPi * (3.0f - std::sqrt(5.0f));
	for (int i = 0; i < n; ++i) {
		const float y = 1.0f - 2.0f * (static_cast<float>(i) + 0.5f) / static_cast<float>(n);
		const float r = std::sqrt(std::max(0.0f, 1.0f - y * y));
		const float phi = golden * static_cast<float>(i);
		dirs.push_back(pct::Point{r * std::cos(phi), y, r * std::sin(phi)});
	}
	return dirs;
}

float varianceAlong(const std::vector<pct::Point>& nb, const pct::Point& d) {
	double sum = 0.0;
	for (const pct::Point& p : nb) {
		sum += static_cast<double>(dot(p, d));
	}
	const double mean = sum / static_cast<double>(nb.size());

	double acc = 0.0;
	for (const pct::Point& p : nb) {
		const double t = static_cast<double>(dot(p, d)) - mean;
		acc += t * t;
	}
	return static_cast<float>(acc / static_cast<double>(nb.size()));
}

pct::Mat3 covariance(const std::vector<pct::Point>& nb) {
	double c[3] = {0.0, 0.0, 0.0};
	for (const pct::Point& p : nb) {
		c[0] += p.x;
		c[1] += p.y;
		c[2] += p.z;
	}
	const double n = static_cast<double>(nb.size());
	c[0] /= n;
	c[1] /= n;
	c[2] /= n;

	double s[3][3] = {{0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}};
	for (const pct::Point& p : nb) {
		const double d[3] = {p.x - c[0], p.y - c[1], p.z - c[2]};
		for (int i = 0; i < 3; ++i) {
			for (int j = 0; j < 3; ++j) {
				s[i][j] += d[i] * d[j];
			}
		}
	}

	pct::Mat3 out;
	for (int i = 0; i < 3; ++i) {
		for (int j = 0; j < 3; ++j) {
			out.m[i][j] = static_cast<float>(s[i][j] / n);
		}
	}
	return out;
}

}  // namespace

int main(int argc, char** argv) {
	if (argc != 3) {
		std::fprintf(stderr, "usage: brute_normal <file.ply> <k>\n");
		return 2;
	}
	try {
		const pct::Cloud cloud = pct::readPly(argv[1]);
		if (cloud.size() < 3) {
			std::fprintf(stderr, "error: need at least 3 points\n");
			return 1;
		}
		const pct::KdTree tree(cloud);
		std::size_t k = static_cast<std::size_t>(std::stoul(argv[2]));
		k = std::min(k, cloud.size());
		if (k < 3) {
			std::fprintf(stderr, "error: need k >= 3\n");
			return 1;
		}

		const std::vector<pct::Point> dirs = sphereDirections(2000);

		double sumDot = 0.0;
		double sumAxis = 0.0;
		float minDot = 1.0f;
		float minAxis = 1.0f;
		float maxRelErr = 0.0f;
		float worstDot = 1.0f;
		pct::Point worst{};

		for (const pct::Point& q : cloud.points()) {
			const std::vector<std::size_t> idx = tree.knn(q, k);
			std::vector<pct::Point> nb;
			nb.reserve(idx.size());
			for (std::size_t i : idx) {
				nb.push_back(tree.pointAt(i));
			}

			// 路径 A：算九个数，交给 Jacobi。
			const pct::Mat3 C = covariance(nb);
			const pct::Eigen3 e = pct::jacobiEigen(C);

			// 路径 B：撒 2000 个方向，每个都算一遍方差，取最小的。
			float bestVar = 1e30f;
			pct::Point bestDir{0.0f, 0.0f, 1.0f};
			for (const pct::Point& d : dirs) {
				const float v = varianceAlong(nb, d);
				if (v < bestVar) {
					bestVar = v;
					bestDir = d;
				}
			}

			const float d1 = std::fabs(dot(bestDir, e.vec[0]));  // 两条路径的方向夹角余弦
			const float d2 = std::fabs(e.vec[0].z);              // 与真实法线 (0,0,1) 的夹角余弦
			// 暴力路径的最小方差不会小于真值，超出量按最大特征值归一化。
			// 除以 bestVar 在 λ0≈0（平面）时会爆炸，那个比值没有意义。
			const float err = std::fabs(bestVar - e.val[0]) / std::max(1e-12f, e.val[2]);

			sumDot += static_cast<double>(d1);
			sumAxis += static_cast<double>(d2);
			minDot = std::min(minDot, d1);
			minAxis = std::min(minAxis, d2);
			maxRelErr = std::max(maxRelErr, err);
			if (d1 < worstDot) {
				worstDot = d1;
				worst = q;
			}
		}

		const double n = static_cast<double>(cloud.size());
		std::printf("points   = %zu  (k = %zu)\n", cloud.size(), k);
		std::printf("brute vs jacobi   |dot| : min %.4f  mean %.4f\n", minDot, sumDot / n);
		std::printf("jacobi vs (0,0,1) |dot| : min %.4f  mean %.4f\n", minAxis, sumAxis / n);
		std::printf("lambda0 vs min variance : max excess / lambda_max %.2e\n", maxRelErr);
		std::printf("worst point = (%.2f, %.2f, %.2f)  |dot| = %.4f\n",
		            static_cast<double>(worst.x), static_cast<double>(worst.y),
		            static_cast<double>(worst.z), worstDot);

		// 两条路径必须给出同一个方向，且 Jacobi 的最小特征向量必须是真实法线。
		// 阈值放宽到 0.99 是因为暴力路径只有 2000 个方向，最近的那根离真值仍有约 2.5°。
		const bool ok = (minDot > 0.99f) && (minAxis > 0.99f) && (maxRelErr < 0.05f);
		std::printf("verdict = %s\n", ok ? "PASS" : "FAIL");
		return ok ? 0 : 1;
	}
	catch (const std::exception& e) {
		std::fprintf(stderr, "error: %s\n", e.what());
		return 1;
	}
}
