/******************************************************************************
 *       SOFA, Simulation Open-Framework Architecture                          *
 ******************************************************************************/
#pragma once

#include <algorithm>
#include <future>
#include <functional>
#include <type_traits>
#include <vector>

namespace CosseratShell::shell
{
// Callers select the worker policy. Keep contiguous ceil-sized chunks and
// consume futures in launch order so floating-point reductions stay unchanged.
template<class Index, class Task>
auto launchAssemblyChunks(Index count, unsigned int workers, Task task)
{
    using Result = std::invoke_result_t<Task, Index, Index>;
    std::vector<std::future<Result>> jobs;
    jobs.reserve(workers);
    const Index chunk = (count + static_cast<Index>(workers) - 1) / workers;
    for (Index first = 0; first < count; first += chunk)
        jobs.emplace_back(std::async(std::launch::async, task,
                                     first, std::min(count, first + chunk)));
    return jobs;
}

template<class Index, class Task>
void forEachAssemblyChunk(Index count, unsigned int workers, Task task)
{
    if (workers <= 1)
        task(Index(0), count);
    else
        for (auto& job : launchAssemblyChunks(count, workers, task))
            job.get();
}
} // namespace CosseratShell::shell
