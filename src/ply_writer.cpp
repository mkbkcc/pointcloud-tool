// MSVC 把 fopen 报成 C4996，这里用 FILE* 是为了精确控制 %.9g 的输出格式
#if defined(_MSC_VER)
#define _CRT_SECURE_NO_WARNINGS 1
#endif

#include <pct/ply_writer.h>

#include <cstdio>
#include <stdexcept>
#include <string>
#include <vector>

namespace pct {

	namespace {

		// 统一的 header 写出。withNormals 决定多三列。
		std::FILE* openForWrite(const std::string& path, std::size_t n, bool withNormals) {
			std::FILE* f = std::fopen(path.c_str(), "wb");
			if (f == nullptr) {
				throw std::runtime_error("cannot open for write: " + path);
			}
			std::fprintf(f, "ply\n");
			std::fprintf(f, "format ascii 1.0\n");
			std::fprintf(f, "comment written by pct::ply_writer\n");
			std::fprintf(f, "element vertex %zu\n", n);
			std::fprintf(f, "property float x\n");
			std::fprintf(f, "property float y\n");
			std::fprintf(f, "property float z\n");
			if (withNormals) {
				std::fprintf(f, "property float nx\n");
				std::fprintf(f, "property float ny\n");
				std::fprintf(f, "property float nz\n");
			}
			std::fprintf(f, "end_header\n");
			return f;
		}

		void closeChecked(std::FILE* f, const std::string& path) {
			if (std::fclose(f) != 0) {
				throw std::runtime_error("failed to flush/close: " + path);
			}
		}

		void putXYZ(std::FILE* f, const Point& p) {
			std::fprintf(f, "%.9g %.9g %.9g",
				static_cast<double>(p.x), static_cast<double>(p.y), static_cast<double>(p.z));
		}

	}  // namespace

	void writePly(const std::string& path, const Cloud& cloud) {
		std::FILE* f = openForWrite(path, cloud.size(), false);
		for (const Point& p : cloud.points()) {
			putXYZ(f, p);
			std::fprintf(f, "\n");
		}
		closeChecked(f, path);
	}

	void writePlyWithNormals(const std::string& path, const Cloud& cloud,
		const std::vector<NormalEstimate>& normals) {
		if (normals.size() != cloud.size()) {
			throw std::invalid_argument(
				"writePlyWithNormals: normals 与 cloud 长度不一致");
		}
		std::FILE* f = openForWrite(path, cloud.size(), true);
		for (std::size_t i = 0; i < cloud.size(); ++i) {
			const Point& p = cloud.points()[i];
			const Point& n = normals[i].direction;
			putXYZ(f, p);
			std::fprintf(f, " %.9g %.9g %.9g\n",
				static_cast<double>(n.x), static_cast<double>(n.y), static_cast<double>(n.z));
		}
		closeChecked(f, path);
	}

}  // namespace pct
