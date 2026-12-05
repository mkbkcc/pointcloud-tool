// KNN 的差分测试：同一份点云、同一组查询，两条互相独立的路径必须给出同样的答案。

#include <pct/kdtree.h>
#include <pct/ply_reader.h>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <exception>
#include <string>
#include <vector>

namespace {

float dist2(const pct::Point& a, const pct::Point& b) {
	const float dx = a.x - b.x;
	const float dy = a.y - b.y;
	const float dz = a.z - b.z;
	return dx * dx + dy * dy + dz * dz;
}

std::vector<float> bruteForce(const pct::Cloud& c, const pct::Point& q, std::size_t k) {
	std::vector<float> d;
	d.reserve(c.size());
	for (const pct::Point& p : c.points()) {
		d.push_back(dist2(q, p));
	}
	std::partial_sort(d.begin(), d.begin() + static_cast<std::ptrdiff_t>(k), d.end());
	d.resize(k);
	return d;
}

}  // namespace

int main(int argc, char** argv) {
	if (argc != 3) {
		std::fprintf(stderr, "usage: knn_check <file.ply> <k>\n");
		return 2;
	}

	try {
		const pct::Cloud cloud = pct::readPly(argv[1]);
		const pct::KdTree tree(cloud);

		std::size_t k = static_cast<std::size_t>(std::stoul(argv[2]));
		k = std::min(k, cloud.size());
		if (k == 0) {
			std::printf("empty cloud or k = 0, nothing to check\n");
			return 0;
		}

		std::size_t checked = 0;
		std::size_t bad = 0;

		for (const pct::Point& q : cloud.points()) {
			++checked;
			const std::vector<std::size_t> got = tree.knn(q, k);
			const std::vector<float> want = bruteForce(cloud, q, k);

			bool ok = (got.size() == want.size());
			for (std::size_t i = 0; ok && i < got.size(); ++i) {
				const float d = dist2(q, tree.pointAt(got[i]));
				if (std::fabs(d - want[i]) > 1e-4f) {
					ok = false;
					std::fprintf(stderr, "mismatch at k=%zu: kd %.6f vs brute %.6f\n",
					             i, static_cast<double>(d), static_cast<double>(want[i]));
				}
			}
			if (!ok) {
				++bad;
				if (bad >= 5) break;  // 错 5 个足够定位，不刷屏
			}
		}

		std::printf("checked %zu queries, mismatch %zu\n", checked, bad);
		return (bad == 0) ? 0 : 1;
	}
	catch (const std::exception& e) {
		std::fprintf(stderr, "error: %s\n", e.what());
		return 1;
	}
}
