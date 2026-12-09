#include "ktime.h"

#include <cstdarg>
#include <cstdio>
#include <string>

double g_program_realtime0 = 0.0;

extern "C" void print_run_log(const char* label, const char* format, ...)
{
    const int label_width = 28;
    std::fprintf(stderr, "[%-*.*s] ", label_width, label_width,
                 label != NULL ? label : "log");
    va_list args;
    va_start(args, format);
    std::vfprintf(stderr, format, args);
    va_end(args);
    std::fputc('\n', stderr);
    std::fflush(stderr);
}

extern "C" void print_run_log_compact(const char* label, const char* format, ...)
{
    std::fprintf(stderr, "[%s] ", label != NULL ? label : "log");
    va_list args;
    va_start(args, format);
    std::vfprintf(stderr, format, args);
    va_end(args);
    std::fputc('\n', stderr);
    std::fflush(stderr);
}

extern "C" void print_run_section(const char* title)
{
    const std::size_t width = 80;
    std::string label = title != NULL ? title : "STAGE";
    if (label.size() > width - 4) label.resize(width - 4);
    const std::size_t padding = width - label.size() - 2;
    const std::string left(padding / 2, '=');
    const std::string right(padding - padding / 2, '=');
    std::fprintf(stderr, "\n%s %s %s\n", left.c_str(), label.c_str(), right.c_str());
    std::fflush(stderr);
}

extern "C" void print_run_summary(double program_start)
{
    const double now = realtime();
    double peak_memory_gb = 0.0;
#if !defined(WIN32) && !defined(_WIN32)
#if defined(__APPLE__)
    peak_memory_gb = static_cast<double>(peak_memory()) /
                     (1024.0 * 1024.0 * 1024.0);
#else
    peak_memory_gb = static_cast<double>(peak_memory()) /
                     (1024.0 * 1024.0);
#endif
#endif
    print_run_log("Run summary",
        "Elapsed time: %.2f s; CPU time: %.2f s; peak memory: %.2f GB",
        now - program_start, cputime(), peak_memory_gb);
}
