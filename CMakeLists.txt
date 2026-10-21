cmake_minimum_required(VERSION 3.14)

include(ExternalProject)
include(FetchContent)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED True)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

project(PALSS VERSION 0.0.1)

add_executable(palss reads.cpp sfs.cpp misc.cpp kmer.cpp graph.cpp gaf.cpp sketch.cpp main_sketch.cpp main_dump.cpp main_sfs.cpp main_sam.cpp main_align.cpp main_kan.cpp main_augment.cpp main.cpp)
set_target_properties(palss PROPERTIES RUNTIME_OUTPUT_DIRECTORY "${CMAKE_SOURCE_DIR}")
target_compile_options(palss PRIVATE -Wall) # -Wno-char-subscripts -Wno-unused-function -Wno-misleading-indentation) # -Wall -Wextra -Wpedantic -Werror)
# add_definitions("-Wp,-w")

find_package(Threads REQUIRED)
find_package(OpenMP REQUIRED)
find_package(OpenSSL REQUIRED)
# find_package(ZSTD REQUIRED)

SET(INCLUDE_DIR ${CMAKE_SOURCE_DIR}/include)
SET(LIB_DIR ${CMAKE_SOURCE_DIR}/lib)

# libhandlegraph
message(STATUS "libhandlegraph will be built from source")
ExternalProject_Add(lhg
    GIT_REPOSITORY https://github.com/vgteam/libhandlegraph.git
    GIT_TAG b95f7637968b4c8c3c4d1bad13aaa1835c607fe0
    # GIT_TAG ec2da41d955e30366b6366b8760fd8646e2c0000 # Oct 27, 2025 - same used in libbdsg
    CMAKE_ARGS -DCMAKE_INSTALL_PREFIX=${CMAKE_SOURCE_DIR} -DCMAKE_INSTALL_LIBDIR=${LIB_DIR}
)

# sdsl-lite
message(STATUS "sdsl-lite will be built from source")
ExternalProject_Add(sdsl
    GIT_REPOSITORY https://github.com/vgteam/sdsl-lite.git
    # GIT_TAG a4c77d4ee040344ee8c0cd185b1d26a3c3a95436 # v2.4.0
    # GIT_TAG 0b861c7f78ecfc2b55c930f3ed669a6a3fdb5a0c # Oct 10, 2026
    # GIT_TAG 30feec1a1cf070df83bce7d880c2283ded96ae40 # v2.3.1, same used in libbdsg
    GIT_TAG 349de444ded81547cb55a718abeada41960531b5 # Oct 28, 2025
    BUILD_IN_SOURCE 1
    UPDATE_COMMAND ""
    CONFIGURE_COMMAND ""
    BUILD_COMMAND ""
    INSTALL_COMMAND BUILD_PORTABLE=1 ./install.sh ${CMAKE_SOURCE_DIR}
)
ExternalProject_Get_Property(sdsl SOURCE_DIR)
SET(SDSL_SRC_DIR ${SOURCE_DIR})

# gbwt
message(STATUS "gbwt will be built from source")
ExternalProject_Add(gbwt
    GIT_REPOSITORY https://github.com/jltsiren/gbwt.git
    # GIT_TAG c2e0199694fe41ec46c61c201c6ae0cd7dd08783 # v1.6
    # GIT_TAG 4c1b5acf0e3da28b0d1402e0b6737e4142c315b4 # v1.5
    GIT_TAG 9e92e4f11bafcb1df92df9adf5991199c0f09f61 # Mar 28, 2026
    BUILD_IN_SOURCE 1
    BUILD_ALWAYS 1
    UPDATE_COMMAND ""
    CONFIGURE_COMMAND ""
    # BUILD_COMMAND make SDSL_DIR=${SDSL_SRC_DIR}
    BUILD_COMMAND make SDSL_DIR=${SDSL_SRC_DIR} INC_DIR=${INCLUDE_DIR} LIB_DIR=${LIB_DIR}
    INSTALL_COMMAND cp -r include/gbwt ${INCLUDE_DIR}
    COMMAND cp lib/libgbwt.a ${LIB_DIR}
)

# gbwtgraph
message(STATUS "gbwtgraph will be built from source")
ExternalProject_Add(gbwtgraph
    GIT_REPOSITORY https://github.com/jltsiren/gbwtgraph.git
    # GIT_TAG e27bc439cf110ac8cca89fcecacda993d2c9df70 # v1.5
    # GIT_TAG 1fff5eb4190274018716868e7a42264a87257235 # v1.4
    GIT_TAG 26760da46c471d9bb51b21faf6e1a016ab6a5bc6 # June 17, 2026
    BUILD_IN_SOURCE 1
    BUILD_ALWAYS 1
    UPDATE_COMMAND ""
    CONFIGURE_COMMAND ""
    # BUILD_COMMAND make SDSL_DIR=${SDSL_SRC_DIR}
    BUILD_COMMAND make SDSL_DIR=${SDSL_SRC_DIR} INC_DIR=${INCLUDE_DIR} LIB_DIR=${LIB_DIR}

    INSTALL_COMMAND cp -r include/gbwtgraph ${INCLUDE_DIR}
    COMMAND cp lib/libgbwtgraph.a ${LIB_DIR}
  )

# libbdsg
message(STATUS "libbdsg will be built from source")
ExternalProject_Add(bdsg
    GIT_REPOSITORY https://github.com/vgteam/libbdsg.git
    GIT_TAG 485b32ba4f217fc054ab613bc4b18088ab66cdfb # Oct 17, 2026
    CMAKE_ARGS -DRUN_DOXYGEN=OFF -DBUILD_PYTHON_BINDINGS=OFF -DCMAKE_INSTALL_PREFIX=${CMAKE_SOURCE_DIR} -DCMAKE_INSTALL_LIBDIR=${LIB_DIR}
)

# xxhash
message(STATUS "xxhash will be built from source")
ExternalProject_Add(xxhash
    GIT_REPOSITORY https://github.com/Cyan4973/xxHash.git
    GIT_TAG c87183a77d67f7d37e3d2d1b7eaac5e7c695e4f0 # v0.8.4
    BUILD_IN_SOURCE 1
    UPDATE_COMMAND ""
    CONFIGURE_COMMAND ""
    BUILD_COMMAND make
    INSTALL_COMMAND ""
)
ExternalProject_Get_Property(xxhash SOURCE_DIR)
SET(XXH_SOURCE_DIR ${SOURCE_DIR})
add_library(XXH STATIC IMPORTED)
set_target_properties(XXH PROPERTIES IMPORTED_LOCATION ${XXH_SOURCE_DIR}/libxxhash.a)
add_dependencies(XXH xxhash)

# ksw2
message(STATUS "ksw2 will be built from source")
ExternalProject_Add(ksw2
    GIT_REPOSITORY https://github.com/lh3/ksw2.git
    GIT_TAG ""
    BUILD_IN_SOURCE 1
    UPDATE_COMMAND ""
    CONFIGURE_COMMAND ""
    BUILD_COMMAND make
    INSTALL_COMMAND ""
)
ExternalProject_Get_Property(ksw2 SOURCE_DIR)
SET(KSW2_INCLUDE_DIR ${SOURCE_DIR})

# ropebwt3
message(STATUS "ropebwt3 will be built from source")
ExternalProject_Add(rb3
    GIT_REPOSITORY https://github.com/lh3/ropebwt3.git
    GIT_TAG dd74c2181dfb63a71a36644e1a20107ebff7bae9 # v3.10 (r281)
    BUILD_IN_SOURCE 1
    UPDATE_COMMAND ""
    CONFIGURE_COMMAND ""
    BUILD_COMMAND "make"
    INSTALL_COMMAND ""
)
ExternalProject_Get_Property(rb3 SOURCE_DIR)
SET(RB3_SOURCE_DIR ${SOURCE_DIR})
SET(RB3_INCLUDE_DIR ${RB3_SOURCE_DIR})
set(rb3-src ${RB3_SOURCE_DIR}/fm-index.c ${RB3_SOURCE_DIR}/rld0.c ${RB3_SOURCE_DIR}/mrope.c ${RB3_SOURCE_DIR}/rope.c ${RB3_SOURCE_DIR}/io.c ${RB3_SOURCE_DIR}/rle.c ${RB3_SOURCE_DIR}/kthread.c ${RB3_SOURCE_DIR}/kalloc.c ${RB3_SOURCE_DIR}/misc.c ${RB3_SOURCE_DIR}/ssa.c ${RB3_SOURCE_DIR}/dawg.c ${RB3_SOURCE_DIR}/libsais.c ${RB3_SOURCE_DIR}/libsais64.c)
set_source_files_properties(${rb3-src} PROPERTIES GENERATED TRUE)
add_library(RB3 OBJECT ${rb3-src})
add_dependencies(RB3 rb3)

# abPOA
SET(PATCH_CMD "")
ExternalProject_Add(abpoa
  GIT_REPOSITORY https://github.com/yangao07/abPOA.git
  GIT_TAG 4ea5d077d670d1da270460b61af258c930f43755 # v1.5.7
  BUILD_IN_SOURCE 1
  UPDATE_COMMAND ""
  CONFIGURE_COMMAND ""
  BUILD_COMMAND make
  INSTALL_COMMAND ""
)
ExternalProject_Get_Property(abpoa SOURCE_DIR BINARY_DIR)
SET(ABPOA_SOURCE_DIR ${SOURCE_DIR})
SET(ABPOA_INCLUDE_DIR ${ABPOA_SOURCE_DIR}/include)
# NOTE: abpoa library will be set manually
# add_library(ABPOA STATIC IMPORTED)
# set_target_properties(ABPOA PROPERTIES IMPORTED_LOCATION ${ABPOA_SOURCE_DIR}/lib/libabpoa.a)

# zstd
message(STATUS "zstd will be built from source")
ExternalProject_Add(zstd
    GIT_REPOSITORY https://github.com/facebook/zstd.git
    GIT_TAG f8745da6ff1ad1e7bab384bd1f9d742439278e99
    BUILD_IN_SOURCE 1
    UPDATE_COMMAND ""
    CONFIGURE_COMMAND ""
    BUILD_COMMAND "make"
    INSTALL_COMMAND ""
)
ExternalProject_Get_Property(zstd SOURCE_DIR)
SET(ZSTD_SOURCE_DIR ${SOURCE_DIR})
SET(ZSTD_INCLUDE_DIR ${ZSTD_SOURCE_DIR})
add_library(ZSTD STATIC IMPORTED)
set_target_properties(ZSTD PROPERTIES IMPORTED_LOCATION ${ZSTD_SOURCE_DIR}/lib/libzstd.so)
add_dependencies(ZSTD zstd)


############################################
### final setup (includes and libraries) ###
############################################

add_dependencies(gbwt sdsl zstd)
add_dependencies(gbwtgraph gbwt lhg)
add_dependencies(bdsg sdsl lhg)
add_dependencies(palss RB3 gbwtgraph bdsg abpoa ksw2 XXH) # KMC

target_include_directories(palss
  PUBLIC ${CMAKE_SOURCE_DIR}/include
  PUBLIC ${RB3_INCLUDE_DIR}
  PUBLIC ${XXH_SOURCE_DIR}
  PUBLIC ${KSW2_INCLUDE_DIR}
  PUBLIC ${ABPOA_INCLUDE_DIR}
  PUBLIC ${PROJECT_SOURCE_DIR}
)

target_link_libraries(palss
    PUBLIC z
    # PUBLIC ZSTD::ZSTD
    # PUBLIC ssl
    # PUBLIC crypto
    # PUBLIC profiler
    PUBLIC pthread
    PUBLIC OpenMP::OpenMP_C
    PUBLIC OpenMP::OpenMP_CXX
    PUBLIC OpenSSL::Crypto
    PUBLIC OpenSSL::SSL

    PUBLIC ${KSW2_INCLUDE_DIR}/ksw2_extd2_sse.o
    PUBLIC ${ABPOA_SOURCE_DIR}/lib/libabpoa.a
    PUBLIC ${XXH_SOURCE_DIR}/libxxhash.a

    PUBLIC ${CMAKE_SOURCE_DIR}/lib/libbdsg.so
    PUBLIC ${CMAKE_SOURCE_DIR}/lib/libgbwtgraph.a
    PUBLIC ${CMAKE_SOURCE_DIR}/lib/libgbwt.a
    PUBLIC ${CMAKE_SOURCE_DIR}/lib/libsdsl.a
    PUBLIC ${CMAKE_SOURCE_DIR}/lib/libhandlegraph.a

    PUBLIC ZSTD
    PUBLIC RB3
)
