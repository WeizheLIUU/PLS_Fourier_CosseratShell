#pragma once
// Debian/Ubuntu's older spdlog uses external fmt and lacks this forwarding
// header. Keep the workaround local to the tight_inclusion build target.
#include <fmt/ranges.h>
