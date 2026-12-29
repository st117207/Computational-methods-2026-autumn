# Заголовок: минимальная версия cmake и метаданные проекта
cmake_minimum_required(VERSION 3.12)
project(NumericalAnalysisRepoTemplate VERSION 02.2026 LANGUAGES CXX)
find_package(Eigen3 REQUIRED)
include_directories(${EIGEN3_INCLUDE_DIR})

# Регистрируем общий код
add_subdirectory(common)
