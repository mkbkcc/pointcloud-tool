#include <pct/cloud.h>
#include <pct/ply_reader.h>
#include <pct/voxel.h>
#include <pct/kdtree.h>
#include <pct/normal.h>
#include <cstdio>
#include <exception>
#include <string>
#include <vector>
static void printStats(const pct::Cloud& c, const char* tag) {
	const pct::Bounds b = c.bounds();
	const pct::Point ct = c.centroid();
	std::printf("%spoints   = %zu\n", tag, c.size());
	if (!b.valid) {
		std::printf("%sbounds   = (empty)\n", tag);
		return;
	}
	std::printf("%smin      = (%.2f, %.2f, %.2f)\n", tag, b.min.x, b.min.y, b.min.z);
	std::printf("%smax      = (%.2f, %.2f, %.2f)\n", tag, b.max.x, b.max.y, b.max.z);
	std::printf("%scentroid = (%.2f, %.2f, %.2f)\n", tag, ct.x, ct.y, ct.z);
}
int main(int argc, char** argv) {
	if (argc != 2 && argc != 3) {
		std::fprintf(stderr, "usage: pct <file.ply> [leafSize]\n");
		return 2;
	}
	try {
		const pct::Cloud cloud = pct::readPly(argv[1]);
		printStats(cloud, "");
		const pct::KdTree tree(cloud);
		bool same = true;
		for (std::size_t i = 0; i < cloud.size(); ++i) {
			const pct::Point& a = cloud.points()[i];
			const pct::Point& b = tree.pointAt(i);
			if (a.x != b.x || a.y != b.y || a.z != b.z) { same = false; break; }
		}
		std::printf("order preserved = %s\n", same ? "yes" : "no");
		std::printf("kdtree   = %zu nodes, height %d\n", tree.nodeCount(), tree.height());

		std::vector<pct::NormalEstimate> normals = pct::estimateNormals(cloud, tree, 20);
		double curvSum = 0.0;
		for (const pct::NormalEstimate& ne : normals) {
			curvSum += static_cast<double>(ne.curvature);
		}
		const double curvMean =
			normals.empty() ? 0.0 : curvSum / static_cast<double>(normals.size());
		std::printf("normals  = %zu, mean curvature = %.5f\n", normals.size(), curvMean);

		if (argc == 3) {
			const float leaf = std::stof(argv[2]);
			pct::Cloud down = pct::voxelDownsample(cloud, leaf);
			std::printf("voxel(%.2f): %zu -> %zu points\n", leaf, cloud.size(), down.size());
			printStats(down, " ");
		}
	}
	catch (const std::exception& e) {
		std::fprintf(stderr, "error: %s\n", e.what());
		return 1;
	}
	return 0;
}
