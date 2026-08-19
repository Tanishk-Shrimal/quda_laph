#include "stop_watch.h"
#include "laph_stdio.h"
#include <chrono>

namespace LaphEnv {

void StopWatch::start()
{
    if (m_running) {
        printLaph("Warning: calling start() on running StopWatch");
    } else {
        m_start_point = std::chrono::high_resolution_clock::now();
        m_running = true;
    }
}

void StopWatch::stop()
{
    if (m_running) {
        auto stop_point = std::chrono::high_resolution_clock::now();
        std::chrono::duration<double> diff = stop_point - m_start_point;
        m_last_interval = diff.count();
        m_total_time += m_last_interval;
        m_running = false;
    } else {
        printLaph("Warning: calling stop() on stopped StopWatch");
    }
}

void StopWatch::reset()
{
    if (m_running) {
        errorLaph("Attempting to reset a running StopWatch");
    }
    m_total_time = 0.0;
    m_last_interval = 0.0;
    m_running = false;
}

double StopWatch::getTimeInSeconds() const
{
    if (m_running) {
        errorLaph("Can only query total time from a stopped StopWatch");
    }
    return m_total_time;
}

double StopWatch::getLastIntervalInSeconds() const
{
    return m_last_interval;
}

bool StopWatch::isRunning() const
{
    return m_running;
}

} // namespace LaphEnv
