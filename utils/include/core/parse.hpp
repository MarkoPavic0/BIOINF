#pragma once

#include "core/sequence.hpp"

#include <memory>
#include <string>
#include <vector>

namespace core {

std::vector<std::unique_ptr<Sequence>> parse_fasta(const std::string& path);
std::vector<std::unique_ptr<Sequence>> parse_fragments(const std::string& path);

}  // namespace core
