#include "infra/ThreadPool.h"

#include <atomic>
#include <iostream>
#include <thread>

int main() {
    ThreadPool* pool = ThreadPool::get_pool(4);
    if (pool != ThreadPool::get_pool() || pool->get_thread_count() != 4) return 1;

    constexpr int JOB_COUNT = 64;
    std::atomic<bool> start{false};
    std::atomic<int> completed{0};
    for (int index = 0; index < JOB_COUNT; index++) {
        pool->add_job([&]() {
            while (!start.load(std::memory_order_acquire)) std::this_thread::yield();
            completed.fetch_add(1, std::memory_order_relaxed);
        });
    }
    start.store(true, std::memory_order_release);
    pool->wait_all();
    if (completed.load(std::memory_order_relaxed) != JOB_COUNT || pool->get_remain_count() != 0) {
        std::cerr << "thread pool did not complete every job" << std::endl;
        return 1;
    }
    return 0;
}
