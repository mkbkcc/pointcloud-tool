// 法线估计的验收程序。

#include <pct/cloud.h>
#include <pct/kdtree.h>
#include <pct/normal.h>
#include <pct/ply_reader.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <exception>
#include <string>
#include <vector>

int main(int argc, char** argv) {
	if (argc != 3) {
		std::fprintf(stderr, "usage: normal_check <file.ply> <k>\n");
		return 2;
	}
	try {
		const pct::Cloud cloud = pct::readPly(argv[1]);
		if (cloud.empty()) {
			std::fprintf(stderr, "error: empty cloud\n");
			return 1;
		}
		const pct::KdTree tree(cloud);
		std::size_t k = static_cast<std::size_t>(std::stoul(argv[2]));
		k = std::min(k, cloud.size());

		std::vector<pct::NormalEstimate> normals = pct::estimateNormals(cloud, tree, k);
		if (normals.size() != cloud.size()) {
			std::fprintf(stderr, "error: got %zu normals for %zu points\n",
			             normals.size(), cloud.size());
			return 1;
		}

		float worstLenErr = 0.0f;
		float worstTilt = 0.0f;
		double sumAbsZ = 0.0;
		double sumCurv = 0.0;
		float maxCurv = 0.0f;

		for (const pct::NormalEstimate& ne : normals) {
			const pct::Point& d = ne.direction;
			const float len = std::sqrt(d.x * d.x + d.y * d.y + d.z * d.z);
			worstLenErr = std::max(worstLenErr, std::fabs(len - 1.0f));

			const float az = std::fabs(d.z);
			sumAbsZ += static_cast<double>(az);
			worstTilt = std::max(worstTilt, 1.0f - az);

			sumCurv += static_cast<double>(ne.curvature);
			maxCurv = std::max(maxCurv, ne.curvature);
		}

		const double n = static_cast<double>(normals.size());
		std::printf("points            = %zu  (k = %zu)\n", cloud.size(), k);
		std::printf("|n| - 1           : max %.2e\n", worstLenErr);
		std::printf("|dot(n,(0,0,1))|  : mean %.4f  max err %.4f\n", sumAbsZ / n, worstTilt);
		std::printf("curvature         : mean %.5f  max %.5f\n", sumCurv / n, maxCurv);

		const pct::Point viewpoint{0.0f, 0.0f, 10.0f};
		pct::orientTowardsViewpoint(cloud, normals, viewpoint);

		std::size_t facingAway = 0;
		for (std::size_t i = 0; i < normals.size(); ++i) {
			const pct::Point& p = cloud.points()[i];
			const pct::Point& d = normals[i].direction;
			const float side = d.x * (viewpoint.x - p.x) + d.y * (viewpoint.y - p.y) +
			                   d.z * (viewpoint.z - p.z);
			if (side <= 0.0f) {
				++facingAway;
			}
		}
		std::printf("after orient      : %zu / %zu still facing away\n", facingAway,
		            normals.size());

		// 判断要看方向：只验「单位长度 + 朝向」会让完全错误的法线也通过。
		// 这里的输入是平面，真值法线就是 ±(0,0,1)，所以 |dot| 必须接近 1。
		const bool ok = (worstLenErr < 1e-4f) && (facingAway == 0) && (worstTilt < 1e-3f);
		std::printf("verdict           : %s\n", ok ? "PASS" : "FAIL");
		return ok ? 0 : 1;
	}
	catch (const std::exception& e) {
		std::fprintf(stderr, "error: %s\n", e.what());
		return 1;
	}
}
