#pragma once

#include <cstddef>
#include <utility>
#include <vector>

namespace pct {

	struct Point {
		float x = 0.0f;
		float y = 0.0f;
		float z = 0.0f;
	};

	struct Bounds {
		Point min;
		Point max;
		bool valid = false;
	};

	class Cloud {
		public:
			Cloud() = default;
			explicit Cloud(std::vector<Point> pts) : pts_(std::move(pts)) {}

			std::size_t size() const noexcept {
				return pts_.size();
			}
			bool empty() const noexcept {
				return pts_.empty();
			}
			const std::vector<Point>& points() const noexcept {
				return pts_;
			}

			void reserve(std::size_t n) {
				pts_.reserve(n);
			}
			void push(const Point& p) {
				pts_.push_back(p);
			}

			// 空云时返回 valid == false，min/max 内容无意义。
			Bounds bounds() const noexcept;

			// 约定：空云返回 (0, 0, 0)，不返回 NaN —— 调用方不必先判空。
			Point centroid() const noexcept;

		private:
			std::vector<Point> pts_;
	};

}  // namespace pct
