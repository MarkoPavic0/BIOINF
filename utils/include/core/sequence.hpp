#pragma once

#include <cstdint>
#include <memory>
#include <string>
#include <vector>

namespace core {

struct Sequence {
    std::string name;
    std::string data;
    std::string quality;

    Sequence(const char* name_ptr, std::uint32_t name_len,
             const char* data_ptr, std::uint32_t data_len)
        : name(name_ptr, name_len), data(data_ptr, data_len) {}

    Sequence(const char* name_ptr, std::uint32_t name_len,
             const char* data_ptr, std::uint32_t data_len,
             const char* quality_ptr, std::uint32_t quality_len)
        : name(name_ptr, name_len),
          data(data_ptr, data_len),
          quality(quality_ptr, quality_len) {}
};

}  // namespace core
