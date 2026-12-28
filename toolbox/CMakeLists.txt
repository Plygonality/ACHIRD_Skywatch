cmake_minimum_required(VERSION 3.20)
project(achird_radio_kernels LANGUAGES NONE)

# Say what to install. CMake's own message names only a variable, CMAKE_CXX_COMPILER.
include(CheckLanguage)
check_language(CXX)
if(NOT CMAKE_CXX_COMPILER)
  message(FATAL_ERROR
    "Achird Radio needs a C++ compiler, and none was found.\n"
    "  Debian, Ubuntu:  sudo apt install g++ python3-dev python3-venv\n"
    "  Fedora:          sudo dnf install gcc-c++ python3-devel\n"
    "  macOS:           xcode-select --install\n"
    "  Windows:         the Visual Studio Build Tools with 'Desktop development with C++'\n"
    "Then install again. To do without a compiler, use a ready-made wheel from the releases page.")
endif()
enable_language(CXX)
find_package(Python 3.11 COMPONENTS Interpreter Development.Module QUIET)
if(NOT Python_Development.Module_FOUND)
  message(FATAL_ERROR
    "Achird Radio needs the header files of Python 3.11 or later, and they were not found.\n"
    "  Debian, Ubuntu:  sudo apt install python3-dev\n"
    "  Fedora:          sudo dnf install python3-devel\n"
    "Then install again.")
endif()

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

set(PYBIND11_FINDPYTHON ON)
find_package(pybind11 CONFIG REQUIRED)
find_package(OpenMP COMPONENTS CXX)

option(ACHIRD_RADIO_NATIVE "Tune for the build machine (-march=native). Off by default: wheels and containers must stay portable." OFF)

pybind11_add_module(_kernels cpp/kernels.cpp)
if(MSVC)
  target_compile_options(_kernels PRIVATE /utf-8 /W3)
else()
  # -ffast-math is deliberately not used: it breaks NaN handling, and results must be reproducible.
  target_compile_options(_kernels PRIVATE -O3 -fno-math-errno -fno-trapping-math -Wall -Wextra)
  if(ACHIRD_RADIO_NATIVE)
    target_compile_options(_kernels PRIVATE -march=native)
  endif()
endif()
if(OpenMP_CXX_FOUND)
  target_link_libraries(_kernels PRIVATE OpenMP::OpenMP_CXX)
endif()
install(TARGETS _kernels DESTINATION achird_radio)
