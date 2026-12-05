#pragma once
#include <pct/cloud.h>
#include <cstddef>
#include <queue>
#include <utility>
#include <vector>
namespace pct {
	class KdTree {
	public:
		explicit KdTree(const Cloud& cloud);
		std::size_t size() const noexcept {
			return points_.size();
		}
		std::size_t nodeCount() const noexcept {
			return nodes_.size();
		}
		int height() const noexcept;
		const Point& pointAt(std::size_t i) const noexcept {
			return points_[i];
		}
		std::vector<std::size_t> knn(const Point& query, std::size_t k) const;
	private:
		struct Node {
			std::size_t pointIndex = 0;
			int axis = 0;
			int left = -1;
			int right = -1;
		};
		int build(std::vector<std::size_t>& idx, std::size_t lo, std::size_t hi, int depth);
		int heightRec(int nodeIdx) const;
		// heap 是"当前最好的 k 个"，大顶堆，堆顶 = 第 k 近（距离最大）。
		void searchRec(int nodeIdx, const Point& q, std::size_t k,
		               std::priority_queue<std::pair<float, std::size_t>>& heap) const;
		std::vector<Point> points_;
		std::vector<Node> nodes_;
		int root_ = -1;
	};
}
