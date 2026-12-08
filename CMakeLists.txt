cmake_minimum_required(VERSION 3.10)
project(slau_solver LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

# По умолчанию собираем Release: для n = 1000 это быстрее Debug в 5-10 раз
if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
    set(CMAKE_BUILD_TYPE Release)
endif()

# Все .cpp из src/ подхватываются автоматически,
# поэтому при добавлении нового файла CMakeLists.txt менять не нужно
file(GLOB SLAU_SOURCES CONFIGURE_DEPENDS "${CMAKE_SOURCE_DIR}/src/*.cpp")

add_executable(slau ${SLAU_SOURCES})
target_include_directories(slau PRIVATE "${CMAKE_SOURCE_DIR}/include")

# Примеры входных данных копируются в папку сборки, чтобы путь
# data/input_example.txt работал при запуске и из терминала, и из CLion
file(COPY "${CMAKE_SOURCE_DIR}/data" DESTINATION "${CMAKE_BINARY_DIR}")

if(MSVC)
    target_compile_options(slau PRIVATE /W4)
else()
    target_compile_options(slau PRIVATE -Wall -Wextra -pedantic)
endif()

# Проверка утечек памяти и выхода за границы: cmake -DSLAU_SANITIZE=ON ..
option(SLAU_SANITIZE "Build with AddressSanitizer and UBSan" OFF)
if(SLAU_SANITIZE AND NOT MSVC)
    target_compile_options(slau PRIVATE -fsanitize=address,undefined -fno-omit-frame-pointer -g)
    target_link_options(slau PRIVATE -fsanitize=address,undefined)
endif()
