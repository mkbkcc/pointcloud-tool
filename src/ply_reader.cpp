#include <pct/ply_reader.h>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace pct {
	namespace {

		[[noreturn]] void fail(const std::string& path, std::size_t line, const std::string& msg) {
			std::ostringstream os;
			os << path << ':' << line << ": " << msg;
			throw std::runtime_error(os.str());
		}

		void stripCr(std::string& s) {
			if (!s.empty() && s.back() == '\r') s.pop_back();
		}

		enum class Fmt { Ascii, BinLE, BinBE };

		struct TypeInfo {
			int size = 0;          // 字节数，0 表示不认识
			bool isFloat = false;
			bool isSigned = false;
		};

		// PLY 1.0 规范的类型名，外加 Cast3D / Open3D 等工具导出的 int8/uint16 别名。
		TypeInfo typeOf(const std::string& t) {
			if (t == "char" || t == "int8") return TypeInfo{ 1, false, true };
			if (t == "uchar" || t == "uint8") return TypeInfo{ 1, false, false };
			if (t == "short" || t == "int16") return TypeInfo{ 2, false, true };
			if (t == "ushort" || t == "uint16") return TypeInfo{ 2, false, false };
			if (t == "int" || t == "int32") return TypeInfo{ 4, false, true };
			if (t == "uint" || t == "uint32") return TypeInfo{ 4, false, false };
			if (t == "int64" || t == "uint64") return TypeInfo{ 8, false, true };
			if (t == "float" || t == "float32") return TypeInfo{ 4, true, true };
			if (t == "double" || t == "float64") return TypeInfo{ 8, true, true };
			return TypeInfo{ 0, false, false };
		}

		struct Header {
			Fmt fmt = Fmt::Ascii;
			std::size_t vertexCount = 0;
			int propCount = 0;              // vertex 记录里有几个属性
			int stride = 0;                 // 一条 vertex 记录的字节数
			int off[3] = { -1, -1, -1 };     // x/y/z 在记录里的字节偏移（x,y,z 顺序）
			TypeInfo type[3];                // x/y/z 各自的标量类型（不一定是 float）
			int index[3] = { -1, -1, -1 };   // x/y/z 是记录里第几个属性（ascii 分支用）
			std::size_t lineNo = 0;          // header 结束时的行号，报错用
		};

		Header parseHeader(std::ifstream& in, const std::string& path) {
			Header h;
			std::string line;

			if (!std::getline(in, line)) fail(path, 0, "empty file");
			stripCr(line);
			if (line != "ply") {
				if (line.rfind("# .PCD", 0) == 0) {
					fail(path, 1, "this is a PCD file, not PLY (pcl_pcd2ply in.pcd out.ply)");
				}
				fail(path, 1, "not a ply file");
			}

			std::size_t lineNo = 1;
			bool sawFormat = false;
			bool headerDone = false;
			bool inVertex = false;

			while (std::getline(in, line)) {
				++lineNo;
				stripCr(line);
				std::istringstream iss(line);
				std::string token;
				if (!(iss >> token)) continue;   // 空行

				if (token == "format") {
					std::string f;
					iss >> f;
					if (f == "ascii") h.fmt = Fmt::Ascii;
					else if (f == "binary_little_endian") h.fmt = Fmt::BinLE;
					else if (f == "binary_big_endian") h.fmt = Fmt::BinBE;
					else fail(path, lineNo, "unsupported format: " + f);
					sawFormat = true;
				}
				else if (token == "comment" || token == "obj_info") {
					continue;
				}
				else if (token == "element") {
					std::string name;
					std::size_t count = 0;
					iss >> name >> count;
					inVertex = (name == "vertex");
					if (inVertex) h.vertexCount = count;
				}
				else if (token == "property") {
					std::string t;
					iss >> t;
					if (t == "list") {
						// property list <count-type> <item-type> <name>
						if (inVertex) {
							fail(path, lineNo, "list property inside vertex element");
						}
						continue;
					}
					std::string name;
					iss >> name;
					if (!inVertex) continue;

					const TypeInfo ti = typeOf(t);
					if (ti.size == 0) fail(path, lineNo, "unknown property type: " + t);

					int axis = -1;
					if (name == "x") axis = 0;
					else if (name == "y") axis = 1;
					else if (name == "z") axis = 2;
					if (axis >= 0) {
						if (h.off[axis] >= 0) fail(path, lineNo, "duplicate property '" + name + "'");
						h.off[axis] = h.stride;
						h.type[axis] = ti;
						h.index[axis] = h.propCount;
					}
					h.stride += ti.size;
					++h.propCount;
				}
				else if (token == "end_header") {
					headerDone = true;
					break;
				}
				else {
					fail(path, lineNo, "unknown header token: " + token);
				}
			}

			h.lineNo = lineNo;
			if (!headerDone) fail(path, lineNo, "no end_header");
			if (!sawFormat) fail(path, lineNo, "no format line");
			if (h.vertexCount == 0) fail(path, lineNo, "zero vertexCount");
			if (h.stride <= 0) fail(path, lineNo, "vertex element has no properties");
			if (h.off[0] < 0) fail(path, lineNo, "no property 'x'");
			if (h.off[1] < 0) fail(path, lineNo, "no property 'y'");
			if (h.off[2] < 0) fail(path, lineNo, "no property 'z'");
			return h;
		}

		void readAsciiBody(std::ifstream& in, const Header& h, const std::string& path, Cloud& cloud) {
			const std::size_t np = static_cast<std::size_t>(h.propCount);
			std::size_t lineNo = h.lineNo;
			std::string line;
			std::vector<double> val(np, 0.0);
			cloud.reserve(h.vertexCount);

			for (std::size_t i = 0; i < h.vertexCount; ++i) {
				++lineNo;
				if (!std::getline(in, line)) fail(path, lineNo, "unexpected EOF in vertex data");
				stripCr(line);
				std::istringstream iss(line);
				for (std::size_t k = 0; k < np; ++k) {
					if (!(iss >> val[k])) fail(path, lineNo, "bad vertex line");
				}
				Point p{};
				float* dst[3] = { &p.x, &p.y, &p.z };
				for (int a = 0; a < 3; ++a) {
					*dst[a] = static_cast<float>(val[static_cast<std::size_t>(h.index[a])]);
				}
				cloud.push(p);
			}
		}

		// ---------- binary ----------
		bool hostIsLittleEndian() {
			const std::uint16_t one = 1;
			return *reinterpret_cast<const unsigned char*>(&one) == 1;
		}

		std::uint16_t swap16(std::uint16_t v) {
			return static_cast<std::uint16_t>((v >> 8) | (v << 8));
		}
		std::uint32_t swap32(std::uint32_t v) {
			return ((v >> 24) & 0x000000FFu) | ((v >> 8) & 0x0000FF00u)
				| ((v << 8) & 0x00FF0000u) | ((v << 24) & 0xFF000000u);
		}
		std::uint64_t swap64(std::uint64_t v) {
			return ((v >> 56) & 0x00000000000000FFull) | ((v >> 40) & 0x000000000000FF00ull)
				| ((v >> 24) & 0x0000000000FF0000ull) | ((v >> 8) & 0x00000000FF000000ull)
				| ((v << 8) & 0x000000FF00000000ull) | ((v << 24) & 0x0000FF0000000000ull)
				| ((v << 40) & 0x00FF000000000000ull) | ((v << 56) & 0xFF00000000000000ull);
		}

		double readScalar(const unsigned char* p, const TypeInfo& t, bool swap) {
			switch (t.size) {
			case 1: {
				if (t.isSigned) { std::int8_t v; std::memcpy(&v, p, 1); return static_cast<double>(v); }
				std::uint8_t v; std::memcpy(&v, p, 1); return static_cast<double>(v);
			}
			case 2: {
				std::uint16_t raw; std::memcpy(&raw, p, 2);
				if (swap) raw = swap16(raw);
				if (t.isSigned) return static_cast<double>(static_cast<std::int16_t>(raw));
				return static_cast<double>(raw);
			}
			case 4: {
				std::uint32_t raw; std::memcpy(&raw, p, 4);
				if (swap) raw = swap32(raw);
				if (t.isFloat) { float f; std::memcpy(&f, &raw, 4); return static_cast<double>(f); }
				if (t.isSigned) return static_cast<double>(static_cast<std::int32_t>(raw));
				return static_cast<double>(raw);
			}
			case 8: {
				std::uint64_t raw; std::memcpy(&raw, p, 8);
				if (swap) raw = swap64(raw);
				if (t.isFloat) { double d; std::memcpy(&d, &raw, 8); return d; }
				if (t.isSigned) return static_cast<double>(static_cast<std::int64_t>(raw));
				return static_cast<double>(raw);
			}
			default:
				return 0.0;
			}
		}

		void readBinaryBody(std::ifstream& in, const Header& h, const std::string& path, Cloud& cloud) {
			const bool swap = (h.fmt == Fmt::BinLE) ? !hostIsLittleEndian() : hostIsLittleEndian();
			const std::size_t stride = static_cast<std::size_t>(h.stride);

			const std::size_t cap = static_cast<std::size_t>(1) << 28;
			if (h.vertexCount > cap / stride) {
				fail(path, h.lineNo, "vertex data too large: " + std::to_string(h.vertexCount)
					+ " points x " + std::to_string(stride) + " bytes");
			}
			const std::size_t total = h.vertexCount * stride;

			std::vector<unsigned char> buf(total);
			in.read(reinterpret_cast<char*>(buf.data()), static_cast<std::streamsize>(total));
			const std::size_t got = static_cast<std::size_t>(in.gcount());
			if (got != total) {
				fail(path, h.lineNo, "truncated vertex data: need " + std::to_string(total)
					+ " bytes, got " + std::to_string(got));
			}

			cloud.reserve(h.vertexCount);
			for (std::size_t i = 0; i < h.vertexCount; ++i) {
				const unsigned char* rec = buf.data() + i * stride;
				Point p{};
				float* dst[3] = { &p.x, &p.y, &p.z };
				for (int a = 0; a < 3; ++a) {
					*dst[a] = static_cast<float>(readScalar(rec + h.off[a], h.type[a], swap));
				}
				cloud.push(p);
			}
		}

	}  // namespace

	Cloud readPly(const std::string& path) {
		std::ifstream in(path, std::ios::binary);
		if (!in) throw std::runtime_error("cannot open " + path);

		const Header h = parseHeader(in, path);
		Cloud cloud;
		if (h.fmt == Fmt::Ascii) readAsciiBody(in, h, path, cloud);
		else readBinaryBody(in, h, path, cloud);
		return cloud;
	}

	Cloud readPlyAscii(const std::string& path) {
		std::ifstream in(path, std::ios::binary);
		if (!in) throw std::runtime_error("cannot open " + path);

		const Header h = parseHeader(in, path);
		if (h.fmt != Fmt::Ascii) {
			fail(path, h.lineNo, "strict ascii reader: file is binary (use readPly() instead)");
		}
		Cloud cloud;
		readAsciiBody(in, h, path, cloud);
		return cloud;
	}
}
