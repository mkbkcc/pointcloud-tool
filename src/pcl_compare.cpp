// 三组对撞：我们的实现 vs PCL 官方实现。

#include <pct/kdtree.h>
#include <pct/normal.h>
#include <pct/ply_reader.h>
#include <pct/voxel.h>

#include <pcl/features/normal_3d.h>
#include <pcl/filters/voxel_grid.h>
#include <pcl/pcl_config.h>
#include <pcl/point_cloud.h>
#include <pcl/point_types.h>
#include <pcl/search/kdtree.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <exception>
#include <string>
#include <vector>

namespace {

using CloudPCL = pcl::PointCloud<pcl::PointXYZ>;
using Key = std::array<float, 3>;

float dist2(const pct::Point& a, const pct::Point& b) {
	const float dx = a.x - b.x;
	const float dy = a.y - b.y;
	const float dz = a.z - b.z;
	return dx * dx + dy * dy + dz * dz;
}

CloudPCL::Ptr toPcl(const pct::Cloud& c) {
	CloudPCL::Ptr out(new CloudPCL);
	out->points.reserve(c.size());
	for (const pct::Point& p : c.points()) {
		out->points.push_back(pcl::PointXYZ(p.x, p.y, p.z));
	}
	out->width = static_cast<std::uint32_t>(out->points.size());
	out->height = 1;
	out->is_dense = true;
	return out;
}

// 坐标压成三元组。不排序 —— 集合比较交给下面的 setDistance。
std::vector<Key> keysOf(const pct::Cloud& c) {
	std::vector<Key> keys;
	keys.reserve(c.size());
	for (const pct::Point& p : c.points()) {
		keys.push_back(Key{p.x, p.y, p.z});
	}
	return keys;
}

std::vector<Key> keysOf(const CloudPCL& c) {
	std::vector<Key> keys;
	keys.reserve(c.points.size());
	for (const pcl::PointXYZ& p : c.points) {
		keys.push_back(Key{p.x, p.y, p.z});
	}
	return keys;
}

float setDistance(const std::vector<Key>& a, const std::vector<Key>& b) {
	pct::Cloud nb;
	nb.reserve(b.size());
	for (const Key& k : b) {
		nb.push(pct::Point{k[0], k[1], k[2]});
	}
	const pct::KdTree tree(nb);

	float worst = 0.0f;
	for (const Key& k : a) {
		const std::vector<std::size_t> hit = tree.knn(pct::Point{k[0], k[1], k[2]}, 1);
		const pct::Point& q = nb.points()[hit[0]];
		const float dx = k[0] - q.x;
		const float dy = k[1] - q.y;
		const float dz = k[2] - q.z;
		const float d = std::sqrt(dx * dx + dy * dy + dz * dz);
		if (d > worst) worst = d;
	}
	return worst;
}

bool compareVoxel(const pct::Cloud& cloud, const CloudPCL::Ptr& pclIn, float leaf) {
	const pct::Cloud mine = pct::voxelDownsample(cloud, leaf);

	pcl::VoxelGrid<pcl::PointXYZ> vg;
	vg.setInputCloud(pclIn);
	vg.setLeafSize(leaf, leaf, leaf);
	CloudPCL pclOut;
	vg.filter(pclOut);

	const std::vector<Key> a = keysOf(mine);
	const std::vector<Key> b = keysOf(pclOut);
	const bool countOk = (a.size() == b.size());

	std::printf("[voxel]   leaf = %.3f\n", static_cast<double>(leaf));
	std::printf("          voxels : mine %zu   pcl %zu   %s\n",
	            a.size(), b.size(), countOk ? "OK" : "COUNT DIFFERS");

	if (!countOk) {
		std::printf("          centroid set : 数量不同，无法配对\n");
		return false;
	}
	if (a.empty()) {
		std::printf("          centroid set : 两边都是空集\n");
		return true;
	}

	const float worst = setDistance(a, b);
	std::printf("          centroid set : max nearest distance = %.2e   %s\n",
	            static_cast<double>(worst), worst < 1e-4f ? "OK" : "MISMATCH");

	return worst < 1e-4f;
}

bool compareKnn(const pct::Cloud& cloud, const CloudPCL::Ptr& pclIn, std::size_t k) {
	const pct::KdTree kd(cloud);
	pcl::search::KdTree<pcl::PointXYZ> pclTree;
	pclTree.setInputCloud(pclIn);

	std::size_t badQueries = 0;
	std::size_t sameIdx = 0;
	double maxRel = 0.0;

	for (const pct::Point& q : cloud.points()) {
		const std::vector<std::size_t> mine = kd.knn(q, k);
		std::vector<float> myD;
		myD.reserve(mine.size());
		for (std::size_t i : mine) {
			myD.push_back(dist2(q, cloud.points()[i]));
		}

		pcl::Indices pIdx;
		std::vector<float> pD;
		pclTree.nearestKSearch(pcl::PointXYZ(q.x, q.y, q.z),
		                       static_cast<int>(k), pIdx, pD);

		bool ok = (myD.size() == pD.size());
		if (ok) {
			for (std::size_t i = 0; i < myD.size(); ++i) {
				// 相对误差：分母至少取 1.0，避免近邻距离接近 0 时放大噪声
				const double ref = std::max(1.0, static_cast<double>(pD[i]));
				const double rel =
				    std::fabs(static_cast<double>(myD[i]) - static_cast<double>(pD[i])) / ref;
				if (rel > maxRel) maxRel = rel;
				if (rel > 1e-4) ok = false;
			}
		}
		if (!ok) ++badQueries;

		bool same = (mine.size() == pIdx.size());
		for (std::size_t i = 0; same && i < mine.size(); ++i) {
			if (static_cast<int>(mine[i]) != pIdx[i]) same = false;
		}
		if (same) ++sameIdx;
	}

	const std::size_t total = cloud.size();
	std::printf("[knn]     queries = %zu   k = %zu\n", total, k);
	std::printf("          sq-dist max rel err = %.2e   bad queries = %zu\n",
	            maxRel, badQueries);
	std::printf("          index identical = %zu / %zu (%.1f%%, 等距时允许不同)\n",
	            sameIdx, total,
	            100.0 * static_cast<double>(sameIdx) / static_cast<double>(total));

	return badQueries == 0;
}

bool compareNormals(const pct::Cloud& cloud, const CloudPCL::Ptr& pclIn, std::size_t k) {
	const pct::KdTree kd(cloud);
	const std::vector<pct::NormalEstimate> mine = pct::estimateNormals(cloud, kd, k);

	pcl::NormalEstimation<pcl::PointXYZ, pcl::Normal> ne;
	ne.setInputCloud(pclIn);
	pcl::search::KdTree<pcl::PointXYZ>::Ptr pclTree(new pcl::search::KdTree<pcl::PointXYZ>);
	ne.setSearchMethod(pclTree);
	ne.setKSearch(static_cast<int>(k));
	pcl::PointCloud<pcl::Normal> pclNormals;
	ne.compute(pclNormals);

	const std::size_t n = std::min(mine.size(), pclNormals.points.size());
	std::size_t planar = 0;
	std::size_t planarBad = 0;
	float minDotPlanar = 1.0f;
	double sumDotPlanar = 0.0;
	double sumDotAll = 0.0;
	double maxCurvDiff = 0.0;

	for (std::size_t i = 0; i < n; ++i) {
		const pct::Point& a = mine[i].direction;
		const pcl::Normal& b = pclNormals.points[i];
		const float dot =
		    std::fabs(a.x * b.normal_x + a.y * b.normal_y + a.z * b.normal_z);
		sumDotAll += static_cast<double>(dot);

		if (mine[i].curvature < 0.1f) {
			++planar;
			sumDotPlanar += static_cast<double>(dot);
			if (dot < minDotPlanar) minDotPlanar = dot;
			if (dot < 0.99f) ++planarBad;
		}

		// 曲率比绝对值：它是比值，量级本来就小，谈相对误差没意义。
		const double dc = std::fabs(static_cast<double>(mine[i].curvature) -
		                            static_cast<double>(b.curvature));
		if (dc > maxCurvDiff) maxCurvDiff = dc;
	}

	const double meanAll = (n > 0) ? (sumDotAll / static_cast<double>(n)) : 0.0;

	std::printf("[normals] points = %zu   k = %zu\n", n, k);
	std::printf("          curvature max |diff| = %.2e\n", maxCurvDiff);
	std::printf("          |dot| all points : mean %.6f\n", meanAll);

	if (planar == 0) {
		std::printf("          planar subset : 0 / %zu —— 对比不适用\n"
		            "          （邻域各向同性，法线本身无唯一解；换 plane.ply 或 wave.ply）\n",
		            n);
		return true;
	}

	const double meanPlanar = sumDotPlanar / static_cast<double>(planar);
	std::printf("          planar subset (curv < 0.1) : %zu / %zu\n", planar, n);
	std::printf("          |dot| planar : min %.6f   mean %.6f   bad(<0.99) = %zu\n",
	            static_cast<double>(minDotPlanar), meanPlanar, planarBad);

	return n == mine.size() && planarBad == 0;
}

}  // namespace

int main(int argc, char** argv) {
	if (argc < 2 || argc > 4) {
		std::fprintf(stderr, "usage: pcl_compare <file.ply> [k] [leaf]\n");
		return 2;
	}

	try {
		const pct::Cloud cloud = pct::readPly(argv[1]);
		if (cloud.size() < 3) {
			std::fprintf(stderr, "error: need at least 3 points, got %zu\n", cloud.size());
			return 1;
		}

		std::size_t k = (argc >= 3) ? static_cast<std::size_t>(std::stoul(argv[2])) : 20;
		k = std::max<std::size_t>(3, std::min(k, cloud.size()));
		const float leaf = (argc >= 4) ? std::stof(argv[3]) : 0.5f;

		std::printf("file   = %s\n", argv[1]);
		std::printf("points = %zu   k = %zu   leaf = %.3f   pcl = %s\n\n",
		            cloud.size(), k, static_cast<double>(leaf), PCL_VERSION_PRETTY);

		const CloudPCL::Ptr pclIn = toPcl(cloud);

		bool ok = true;
		ok = compareVoxel(cloud, pclIn, leaf) && ok;
		std::printf("\n");
		ok = compareKnn(cloud, pclIn, k) && ok;
		std::printf("\n");
		ok = compareNormals(cloud, pclIn, k) && ok;

		std::printf("\nverdict = %s\n", ok ? "ALL MATCH" : "DIFFERENCES FOUND");
		return ok ? 0 : 1;
	}
	catch (const std::exception& e) {
		std::fprintf(stderr, "error: %s\n", e.what());
		return 1;
	}
}
