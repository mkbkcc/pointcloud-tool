#include <pct/kdtree.h>
#include <algorithm>
namespace pct {
	namespace {
		float coord(const Point& p, int axis) {
			if (axis == 0)return p.x;
			else if (axis == 1)return p.y;
			return p.z;
		}
		float dist2(const Point& a, const Point& b) {
			const float dx = a.x - b.x;
			const float dy = a.y - b.y;
			const float dz = a.z - b.z;
			return dx * dx + dy * dy + dz * dz;
		}
	}
	KdTree::KdTree(const Cloud& cloud) :points_(cloud.points()) {
		std::vector<std::size_t> idx(points_.size());
		for (std::size_t i = 0; i < idx.size(); i++) {
			idx[i] = i;
		}
		nodes_.reserve(points_.size());
		root_ = build(idx, 0, idx.size(), 0);
	}
	int KdTree::build(std::vector<std::size_t>& idx, std::size_t lo, std::size_t hi, int depth) {
		if (lo >= hi) {
			return -1;
		}
		const int axis = depth % 3;
		const std::size_t mid = lo + (hi - lo) / 2;
		std::nth_element(idx.begin() + lo, idx.begin() + mid, idx.begin() + hi, [this, axis](const std::size_t& a, const std::size_t& b) {return coord(points_[a], axis) < coord(points_[b], axis); });
		const int myIndex = static_cast<int>(nodes_.size());
		nodes_.push_back(Node{ idx[mid],axis,-1,-1 });
		const int l = build(idx, lo, mid, depth + 1);
		const int r = build(idx, mid + 1, hi, depth + 1);
		nodes_[myIndex].left = l;
		nodes_[myIndex].right = r;
		return myIndex;
	}
	int KdTree::heightRec(int nodeIdx) const {
		if (nodeIdx < 0) return 0;
		const Node& n = nodes_[nodeIdx];
		return 1 + std::max(heightRec(n.left), heightRec(n.right));
	}
	int KdTree::height() const noexcept {
		return heightRec(root_);
	}
	void KdTree::searchRec(int nodeIdx, const Point& q, std::size_t k, std::priority_queue<std::pair<float, std::size_t>>& heap) const {
		if (nodeIdx < 0) return;
		const Node& n = nodes_[nodeIdx];
		const float d = dist2(q, points_[n.pointIndex]);
		if (heap.size() < k)heap.push({ d, n.pointIndex });
		else if (d < heap.top().first) {
			heap.pop();
			heap.push({ d, n.pointIndex });
		}
		const float diff = coord(q, n.axis) - coord(points_[n.pointIndex], n.axis);
		const int nearIdx = (diff < 0) ? n.left : n.right;
		const int farIdx = (diff < 0) ? n.right : n.left;
		searchRec(nearIdx, q, k, heap);
		if (heap.size() < k || diff * diff < heap.top().first)searchRec(farIdx, q, k, heap);
	}
	std::vector<std::size_t> KdTree::knn(const Point& query, std::size_t k) const {
		std::vector<std::size_t>out;
		if (k == 0 || root_ < 0)return out;
		k = std::min(k, points_.size());
		std::priority_queue<std::pair<float, std::size_t>>heap;
		searchRec(root_, query, k, heap);
		out.reserve(heap.size());
		while (!heap.empty()) {
			out.push_back(heap.top().second);
			heap.pop();
		}
		std::reverse(out.begin(), out.end());
		return out;
	}
}
