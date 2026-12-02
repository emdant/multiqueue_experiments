#ifndef BENCHMARK_UTIL_MEMORY_H_
#define BENCHMARK_UTIL_MEMORY_H_

// Process memory probes for PROFILE_MEMORY builds, read from /proc/self/status.
//
// VmRSS is the resident set size now, VmHWM its peak ("high water mark"). Writing
// "5" to /proc/self/clear_refs (Linux >= 4.0) resets VmHWM to the current VmRSS,
// so the peak can be measured over a single SSSP run. Only pages that have been
// touched are resident: memory that is reserved but never written does not count.

#include <cstdint>
#include <fstream>
#include <iostream>
#include <malloc.h>
#include <sstream>
#include <string>

namespace memory_profile {

struct proc_memory {
  int64_t rss_bytes = -1;  // VmRSS
  int64_t peak_bytes = -1; // VmHWM
};

inline proc_memory read() {
  proc_memory m;
  std::ifstream status("/proc/self/status");
  std::string line;
  while (std::getline(status, line)) {
    std::istringstream fields(line);
    std::string key;
    int64_t kb;
    if (!(fields >> key >> kb))
      continue;
    if (key == "VmRSS:")
      m.rss_bytes = kb * 1024;
    else if (key == "VmHWM:")
      m.peak_bytes = kb * 1024;
  }
  return m;
}

// Reset the peak (VmHWM) to the current resident size.
inline bool reset_peak() {
  std::ofstream clear_refs("/proc/self/clear_refs");
  clear_refs << "5";
  clear_refs.flush();
  return clear_refs.good();
}

// Return freed heap memory to the OS, so that it is neither counted in a
// baseline nor silently reused by later allocations.
inline void trim() {
  malloc_trim(0);
}

inline void print(const char* label, int64_t bytes) {
  std::cout << label << ": " << bytes << std::endl;
}

} // namespace memory_profile

#endif // BENCHMARK_UTIL_MEMORY_H_
