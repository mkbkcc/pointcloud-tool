#pragma once

#include <pct/cloud.h>
#include <pct/normal.h>

#include <string>
#include <vector>

namespace pct {

void writePly(const std::string& path, const Cloud& cloud);

void writePlyWithNormals(const std::string& path, const Cloud& cloud,
                         const std::vector<NormalEstimate>& normals);

}  // namespace pct
