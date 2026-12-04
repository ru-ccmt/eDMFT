// @Copyright 2007 Kristjan Haule
// 
#ifndef __TIMER__
#define __TIMER__
// Detailed timers run inside the Monte Carlo proposal loop. A monotonic
// elapsed-time clock avoids querying process accounting at every move.
#ifdef _TIME
#ifdef CTQMC_CPU_TIMERS
#include <sys/times.h>
#include <unistd.h>
class Timer {
  tms begin;
  const long ticks_per_second = sysconf(_SC_CLK_TCK);
  double elapsed_time = 0.0;
public:
  static const char* units() { return "process CPU seconds"; }
  void reset() { elapsed_time = 0.0; }
  void start() { times(&begin); }
  void stop() {
    tms end;
    times(&end);
    elapsed_time += double(end.tms_utime - begin.tms_utime) / ticks_per_second
                  + double(end.tms_stime - begin.tms_stime) / ticks_per_second;
  }
  double elapsed() const { return elapsed_time; }
};
#else
#include <time.h>
class Timer {
  // Profiling needs monotonic awake time. macOS provides a raw uptime
  // clock; retain the POSIX monotonic clock on other platforms.
  static clockid_t elapsed_clock() {
#if defined(__APPLE__) && defined(CLOCK_UPTIME_RAW)
    return CLOCK_UPTIME_RAW;
#else
    return CLOCK_MONOTONIC;
#endif
  }
  timespec begin;
  double elapsed_time = 0.0;
public:
  static const char* units() { return "elapsed seconds"; }
  void reset() { elapsed_time = 0.0; }
  void start() { clock_gettime(elapsed_clock(), &begin); }
  void stop() {
    timespec end;
    clock_gettime(elapsed_clock(), &end);
    elapsed_time += double(end.tv_sec - begin.tv_sec) + 1.e-9 * (end.tv_nsec - begin.tv_nsec);
  }
  double elapsed() const { return elapsed_time; }
};
#endif
#else
class Timer {
public:
  void reset() {}
  void start() {}
  void stop() {}
  double elapsed() const { return 0.0; }
};
#endif

#endif /* __TIMER__ */
