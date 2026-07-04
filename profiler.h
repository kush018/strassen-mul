
#ifndef _PROFILER_H
#define _PROFILER_H

#ifdef PROFILE

#include <stdint.h>
extern uint64_t profiler_cpu_time;
extern int profiler_isbusy;

#define PROFILE_START_TIMER() \
    int did_acquire_timer = 0; \
    struct timespec start_time; \
    if (!profiler_isbusy) { \
        profiler_isbusy = 1; \
        did_acquire_timer = 1; \
        if (clock_gettime(CLOCK_PROCESS_CPUTIME_ID, &start_time) != 0) { \
            error_at_line(0, errno, __FILE__, __LINE__, "%s: Unable to obtain CPU time", __FUNCTION__); \
            abort(); \
        } \
    }

#define PROFILE_END_TIMER() \
    struct timespec end_time; \
    if (did_acquire_timer) { \
        if (clock_gettime(CLOCK_PROCESS_CPUTIME_ID, &end_time) != 0) { \
            error_at_line(0, errno, __FILE__, __LINE__, "%s: Unable to obtain CPU time", __FUNCTION__); \
            abort(); \
        } \
        profiler_cpu_time = 1000*1000*1000*(end_time.tv_sec - start_time.tv_sec); \
        profiler_cpu_time += (end_time.tv_nsec - start_time.tv_nsec); \
        profiler_isbusy = 0; \
    }

#else

#define PROFILE_START_TIMER()
#define PROFILE_END_TIMER()

#endif

#endif
