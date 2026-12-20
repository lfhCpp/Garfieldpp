#pragma once
#include <cstddef>
namespace Garfield {
/// Free and total bytes on the current CUDA device, if available.
bool GetDeviceMemory(std::size_t& available, std::size_t& total);
}  // namespace Garfield
