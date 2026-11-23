cmake_minimum_required(VERSION 3.20)
project(multiperfect LANGUAGES C CXX)

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

option(MPFN_NATIVE "Tune for the build machine (-march=native) on GCC/Clang" OFF)

# The search code requires BMI1/BMI2 (PEXT, BEXTR), POPCNT and SSE4.1.
if(MSVC)
  set(MPFN_FLAGS /O2 /EHsc /arch:AVX2 /utf-8)
  set(MPFN_DEFS _CRT_SECURE_NO_WARNINGS)
else()
  if(MPFN_NATIVE)
    set(MPFN_FLAGS -O2 -march=native)
  else()
    set(MPFN_FLAGS -O2 -mavx2 -mbmi -mbmi2 -mpopcnt)
  endif()
  set(MPFN_DEFS)
endif()

# inifiles.c is #included by mpfn.cpp rather than compiled separately.
# mpfn packs the small primes into 12 64-bit words; mpfn8 and mpfn10 are the same program built for 8 and 10 words
# (MPFN_WORDS), for small-prime layouts that fit them (Layout= in mpfn.ini).
include(CheckIPOSupported)
check_ipo_supported(RESULT MPFN_IPO OUTPUT MPFN_IPO_ERROR)
foreach(words 12 8 10)
  if(words EQUAL 12)
    set(t mpfn)
  else()
    set(t mpfn${words})
  endif()
  add_executable(${t} src/mpfn/mpfn.cpp src/chainbuild/chainbuild.cpp)
  target_include_directories(${t} PRIVATE src/mpfn src/chainbuild)
  target_compile_options(${t} PRIVATE ${MPFN_FLAGS})
  if(MSVC)
    # Debug information (mpfn.pdb) so a crash can print its stack
    target_compile_options(${t} PRIVATE /Zi)
    target_link_options(${t} PRIVATE /DEBUG /OPT:REF /OPT:ICF)
  endif()
  target_compile_definitions(${t} PRIVATE ${MPFN_DEFS} MPFN_WORDS=${words})
  # Link-time optimization (/GL /LTCG, -flto): about 1.2x faster search with MSVC
  if(MPFN_IPO)
    set_property(TARGET ${t} PROPERTY INTERPROCEDURAL_OPTIMIZATION_RELEASE TRUE)
  endif()
endforeach()

# Sigma chain database builder: chains -> massage -> chains.tmp -> massage1 -> chainsNNN.db
add_executable(massage src/chainbuild/massage.cpp src/chainbuild/chainbuild.cpp)
add_executable(massage1 src/chainbuild/massage1.cpp src/chainbuild/chainbuild.cpp)
foreach(t massage massage1)
  target_compile_options(${t} PRIVATE $<IF:$<CXX_COMPILER_ID:MSVC>,/O2 /EHsc,-O2>)
  target_compile_definitions(${t} PRIVATE ${MPFN_DEFS})
endforeach()

enable_testing()
find_package(Python3 3.8 REQUIRED COMPONENTS Interpreter)
foreach(case verify refind refind_wide refind_s1 refind_s2 refind_s3 refind_d6 refind_builtin search search_high
             search_par_t2 search_par_t7 search_par_w1 search_high_par_t3 search_high_par_t16 search_high_par_w1
             search_bf_t2 search_bf_t7 chainbuild)
  add_test(NAME golden_${case}
    COMMAND Python3::Interpreter ${CMAKE_SOURCE_DIR}/tests/golden.py
            --bin-dir $<TARGET_FILE_DIR:mpfn> --case ${case})
endforeach()

# Every known MPFN checked with exact arithmetic, independently of the chain database (~45 s)
add_test(NAME data_mpfn
  COMMAND Python3::Interpreter ${CMAKE_SOURCE_DIR}/tools/verify_mpfn.py ${CMAKE_SOURCE_DIR}/data/mpfn.db)

# data/heuristics.txt must be the pruning statistics fitted from data/mpfn.db
add_test(NAME data_heuristics
  COMMAND Python3::Interpreter ${CMAKE_SOURCE_DIR}/tools/heuristic_stats.py --check ${CMAKE_SOURCE_DIR}/data/heuristics.txt)

# data/mpfn.srt must be data/mpfn.db sorted
add_test(NAME data_mpfn_sorted
  COMMAND Python3::Interpreter ${CMAKE_SOURCE_DIR}/tools/sort_mpfn.py --check)

# Arithmetic consistency of the raw and processed sigma chain data
add_test(NAME data_chains
  COMMAND Python3::Interpreter ${CMAKE_SOURCE_DIR}/tools/check_chains.py
          ${CMAKE_SOURCE_DIR}/data/chains ${CMAKE_SOURCE_DIR}/data/chains168.db)
