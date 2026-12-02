include(FetchContent)
FetchContent_Declare(
    cudawrappers
    GIT_REPOSITORY https://github.com/nlesc-recruit/cudawrappers.git
    GIT_TAG 1.0.0)
set(CUDAWRAPPERS_COMPONENTS cu nvrtc nvtx)

FetchContent_MakeAvailable(cudawrappers)
