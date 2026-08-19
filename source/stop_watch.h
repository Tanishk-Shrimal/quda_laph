#ifndef STOP_WATCH_H
#define STOP_WATCH_H

#include <chrono>

namespace LaphEnv {

class StopWatch
{
private:
    std::chrono::high_resolution_clock::time_point m_start_point;
    double m_total_time = 0.0;
    double m_last_interval = 0.0;
    bool m_running = false;

    StopWatch(const StopWatch &intimer) = delete;
    StopWatch& operator=(const StopWatch &in) = delete;

public:
    StopWatch() : m_total_time(0.0), m_last_interval(0.0), m_running(false) {}
    ~StopWatch() {}

    void start();
    void stop();
    void reset();

    double getTimeInSeconds() const;
    double getLastIntervalInSeconds() const;
    bool isRunning() const;
};

} // namespace LaphEnv

#endif // STOP_WATCH_H
