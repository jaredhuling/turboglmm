// Installed memory in bytes, or 0 if unknown. In a file of its own because windows.h
// defines macros that conflict with other headers.
#ifdef _WIN32
#define WIN32_LEAN_AND_MEAN
#define NOMINMAX
#include <windows.h>
double installed_memory() {
    MEMORYSTATUSEX s; s.dwLength = sizeof s;
    return GlobalMemoryStatusEx(&s) ? static_cast<double>(s.ullTotalPhys) : 0;
}
#else
#include <unistd.h>
double installed_memory() {
    const long n = sysconf(_SC_PHYS_PAGES), size = sysconf(_SC_PAGESIZE);
    return n > 0 && size > 0 ? static_cast<double>(n) * static_cast<double>(size) : 0;
}
#endif
