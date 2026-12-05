#pragma once
#include <string>
#include <pct/cloud.h>
namespace pct {

	Cloud readPly(const std::string& path);

	Cloud readPlyAscii(const std::string& path);
}
