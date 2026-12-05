// PLY 读取器的验收：正常读取 + 各类错误输入

#include <pct/cloud.h>
#include <pct/ply_reader.h>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <stdexcept>
#include <string>
#include <system_error>
#include <vector>

namespace {

	int g_total = 0;
	int g_pass = 0;

	void check(const char* name, bool ok, const std::string& detail) {
		++g_total;
		if (ok) ++g_pass;
		std::printf("%-34s %-4s %s\n", name, ok ? "PASS" : "FAIL", detail.c_str());
	}

	bool sameFloat(float a, float b) {
		std::uint32_t x = 0, y = 0;
		std::memcpy(&x, &a, 4);
		std::memcpy(&y, &b, 4);
		return x == y;
	}

	struct Buf {
		std::vector<unsigned char> b;
		bool be = false;

		explicit Buf(bool bigEndian) : be(bigEndian) {}

		void u8(unsigned v) {
			b.push_back(static_cast<unsigned char>(v & 0xFFu));
		}
		void u32(std::uint32_t v) {
			if (be) {
				b.push_back(static_cast<unsigned char>((v >> 24) & 0xFFu));
				b.push_back(static_cast<unsigned char>((v >> 16) & 0xFFu));
				b.push_back(static_cast<unsigned char>((v >> 8) & 0xFFu));
				b.push_back(static_cast<unsigned char>(v & 0xFFu));
			}
			else {
				b.push_back(static_cast<unsigned char>(v & 0xFFu));
				b.push_back(static_cast<unsigned char>((v >> 8) & 0xFFu));
				b.push_back(static_cast<unsigned char>((v >> 16) & 0xFFu));
				b.push_back(static_cast<unsigned char>((v >> 24) & 0xFFu));
			}
		}
		void f32(float f) {
			std::uint32_t x = 0;
			std::memcpy(&x, &f, 4);
			u32(x);
		}
		void f64(double d) {
			std::uint64_t x = 0;
			std::memcpy(&x, &d, 8);
			for (int i = 0; i < 8; ++i) {
				const int shift = be ? (7 - i) : i;
				b.push_back(static_cast<unsigned char>((x >> (shift * 8)) & 0xFFull));
			}
		}
	};

	std::string headerText(const std::string& fmt, std::size_t count, const std::string& props) {
		std::string s = "ply\n";
		s += "format " + fmt + " 1.0\n";
		s += "comment synthetic sample, written by ply_check\n";
		s += "element vertex " + std::to_string(count) + "\n";
		s += props;
		s += "end_header\n";
		return s;
	}

	void writeFile(const std::filesystem::path& p, const std::string& head, const Buf& body) {
		std::ofstream out(p, std::ios::binary);
		out.write(head.data(), static_cast<std::streamsize>(head.size()));
		out.write(reinterpret_cast<const char*>(body.b.data()),
			static_cast<std::streamsize>(body.b.size()));
	}

	const char* kProps3 = "property float x\nproperty float y\nproperty float z\n";

	// 9 个点的分量，1..9。三份文件（ascii / le / be）共用。
	const float kRef[3][3] = {
		{ 1.0f, 2.0f, 3.0f },
		{ 4.0f, 5.0f, 6.0f },
		{ 7.0f, 8.0f, 9.0f },
	};

	std::string pointText(const pct::Cloud& c, std::size_t i) {
		if (i >= c.size()) return "<out of range>";
		const pct::Point& p = c.points()[i];
		char buf[128];
		std::snprintf(buf, sizeof(buf), "(%.6g, %.6g, %.6g)", static_cast<double>(p.x),
			static_cast<double>(p.y), static_cast<double>(p.z));
		return buf;
	}

}  // namespace

int main() {
	namespace fs = std::filesystem;
	const fs::path dir = fs::temp_directory_path();
	std::vector<fs::path> cleanup;

	auto tmp = [&](const char* name) {
		fs::path p = dir / name;
		cleanup.push_back(p);
		return p;
	};

	std::printf("== PLY 读取：三种编码读出同一结果 ==\n");

	// ---- 1) binary_little_endian，三个 float ----
	{
		Buf body(false);
		for (const auto& row : kRef) { body.f32(row[0]); body.f32(row[1]); body.f32(row[2]); }
		const fs::path p = tmp("_ply_check_le.ply");
		writeFile(p, headerText("binary_little_endian", 3, kProps3), body);

		const pct::Cloud c = pct::readPly(p.string());
		bool ok = (c.size() == 3);
		for (std::size_t i = 0; ok && i < 3; ++i) {
			ok = sameFloat(c.points()[i].x, kRef[i][0])
				&& sameFloat(c.points()[i].y, kRef[i][1])
				&& sameFloat(c.points()[i].z, kRef[i][2]);
		}
		check("binary_le 3 x float", ok,
			"n=" + std::to_string(c.size()) + "  p0=" + pointText(c, 0)
			+ (c.size() == 3 ? "" : "  [期望 3 点，浮点逐位相等]"));
	}

	{
		Buf body(true);
		for (const auto& row : kRef) { body.f32(row[0]); body.f32(row[1]); body.f32(row[2]); }
		const fs::path p = tmp("_ply_check_be.ply");
		writeFile(p, headerText("binary_big_endian", 3, kProps3), body);

		const pct::Cloud c = pct::readPly(p.string());
		bool ok = (c.size() == 3);
		for (std::size_t i = 0; ok && i < 3; ++i) {
			ok = sameFloat(c.points()[i].x, kRef[i][0])
				&& sameFloat(c.points()[i].y, kRef[i][1])
				&& sameFloat(c.points()[i].z, kRef[i][2]);
		}
		check("binary_be 3 x float", ok,
			"n=" + std::to_string(c.size()) + "  p0=" + pointText(c, 0)
			+ (c.size() == 3 ? "" : "  [与 le 必须逐位相同]"));
	}

	std::printf("\n== PLY 读取：真实文件的属性布局 ==\n");

	{
		Buf body(false);
		const float pts[2][3] = { { 0.5f, -1.25f, 3.0f }, { -2.0f, 0.0f, 1.5f } };
		for (const auto& q : pts) {
			body.f32(q[0]); body.f32(q[1]); body.f32(q[2]);
			body.f32(0.0f); body.f32(0.0f); body.f32(1.0f);   // nx ny nz
			body.u8(255); body.u8(128); body.u8(0);           // r g b
		}
		const fs::path p = tmp("_ply_check_rgb.ply");
		writeFile(p, headerText("binary_little_endian", 2,
			"property float x\nproperty float y\nproperty float z\n"
			"property float nx\nproperty float ny\nproperty float nz\n"
			"property uchar red\nproperty uchar green\nproperty uchar blue\n"), body);

		const pct::Cloud c = pct::readPly(p.string());
		bool ok = (c.size() == 2);
		if (ok) {
			ok = sameFloat(c.points()[0].z, 3.0f) && sameFloat(c.points()[1].x, -2.0f)
				&& sameFloat(c.points()[1].z, 1.5f);
		}
		check("binary_le 6f + 3uchar (stride 27)", ok,
			"n=" + std::to_string(c.size()) + "  p1=" + pointText(c, 1));
	}

	{
		Buf body(false);
		body.f64(3.0); body.u8(7); body.f64(-1.5); body.f64(0.25);
		body.f64(-4.0); body.u8(9); body.f64(2.5); body.f64(6.0);
		const fs::path p = tmp("_ply_check_shuffled.ply");
		writeFile(p, headerText("binary_little_endian", 2,
			"property double z\nproperty uchar red\n"
			"property double y\nproperty double x\n"), body);

		const pct::Cloud c = pct::readPly(p.string());
		bool ok = (c.size() == 2)
			&& sameFloat(c.points()[0].x, 0.25f) && sameFloat(c.points()[0].y, -1.5f)
			&& sameFloat(c.points()[0].z, 3.0f)
			&& sameFloat(c.points()[1].x, 6.0f) && sameFloat(c.points()[1].y, 2.5f)
			&& sameFloat(c.points()[1].z, -4.0f);
		check("binary_le z/r/y/x + double", ok,
			"p0=" + pointText(c, 0) + "  p1=" + pointText(c, 1));
	}

	{
		Buf body(false);
		for (const auto& row : kRef) { body.f32(row[0]); body.f32(row[1]); body.f32(row[2]); }
		body.u8(3);                 // face: list 长度
		body.u32(0); body.u32(1); body.u32(2);   // 3 个顶点索引

		std::string props = kProps3;
		props += "element face 1\nproperty list uchar int vertex_indices\n";

		const fs::path p = tmp("_ply_check_face.ply");
		writeFile(p, headerText("binary_little_endian", 3, props), body);

		const pct::Cloud c = pct::readPly(p.string());
		bool ok = (c.size() == 3) && sameFloat(c.points()[2].z, 9.0f);
		check("binary_le + element face", ok,
			"n=" + std::to_string(c.size()) + "  p2=" + pointText(c, 2)
			+ (c.size() == 3 ? "" : "  [face 不应被当成顶点]"));
	}

	std::printf("\n== PLY 读取：必须拒绝的输入 ==\n");

	{
		Buf body(false);
		body.f32(1.0f); body.f32(2.0f); body.f32(3.0f);
		body.f32(4.0f); body.f32(5.0f); body.f32(6.0f);   // 少了第三点
		const fs::path p = tmp("_ply_check_trunc.ply");
		writeFile(p, headerText("binary_little_endian", 3, kProps3), body);

		bool threw = false;
		std::string msg;
		try {
			(void)pct::readPly(p.string());
		}
		catch (const std::runtime_error& e) {
			threw = true;
			msg = e.what();
		}
		check("truncated binary -> throw", threw, threw ? msg : "没有抛异常，静默返回了");
	}

	std::printf("\n== PLY 读取：ascii 回归（重构不能改坏原有路径）==\n");

	{
		std::string body;
		for (const auto& row : kRef) {
			body += std::to_string(static_cast<int>(row[2])) + " "
				+ std::to_string(static_cast<int>(row[1])) + " "
				+ std::to_string(static_cast<int>(row[0])) + "\n";   // z y x
		}
		const fs::path p = tmp("_ply_check_ascii.ply");
		{
			std::ofstream out(p, std::ios::binary);
			const std::string head = headerText("ascii", 3,
				"property float z\nproperty float y\nproperty float x\n");
			out.write(head.data(), static_cast<std::streamsize>(head.size()));
			out.write(body.data(), static_cast<std::streamsize>(body.size()));
		}

		const pct::Cloud c = pct::readPly(p.string());
		bool ok = (c.size() == 3);
		for (std::size_t i = 0; ok && i < 3; ++i) {
			ok = sameFloat(c.points()[i].x, kRef[i][0])
				&& sameFloat(c.points()[i].y, kRef[i][1])
				&& sameFloat(c.points()[i].z, kRef[i][2]);
		}
		check("ascii z/y/x == binary_le", ok,
			"p0=" + pointText(c, 0) + (c.size() == 3 ? "" : "  [应与 le 逐位相同]"));
	}

	{
		const fs::path p = dir / "_ply_check_le.ply";   // 复用第 1 条写下的 le 文件
		// 先确认文件真的存在，否则"打开失败"也会被 catch 成"抛异常了"，形成假阳性。
		const bool exists = fs::exists(p);
		bool threw = false;
		std::string msg;
		try {
			(void)pct::readPlyAscii(p.string());
		}
		catch (const std::runtime_error& e) {
			threw = true;
			msg = e.what();
		}
		check("readPlyAscii rejects binary", exists && threw,
			!exists ? "前置文件不存在，本条无效" : (threw ? msg : "没有抛异常"));
	}

	for (const fs::path& p : cleanup) {
		std::error_code ec;
		fs::remove(p, ec);
	}

	std::printf("\n%d / %d passed\n", g_pass, g_total);
	return (g_pass == g_total) ? 0 : 1;
}
