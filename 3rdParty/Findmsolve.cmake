set(MSOLVE_PREFIX "" CACHE PATH "path ")

find_path(MSOLVE_INCLUDE_DIR msolve
  PATHS ${MSOLVE_PREFIX}/include /usr/include /usr/local/include NO_DEFAULT_PATH)

find_library(MSOLVE_LIBRARY NAMES msolve
  PATHS ${MSOLVE_PREFIX}/lib /usr/lib /usr/local/lib NO_DEFAULT_PATH)

find_library(NEOGB_LIBRARY NAMES neogb
  PATHS ${MSOLVE_PREFIX}/lib /usr/lib /usr/local/lib NO_DEFAULT_PATH)

add_library(msolve INTERFACE)

if(MSOLVE_INCLUDE_DIR AND MSOLVE_LIBRARY AND NEOGB_LIBRARY)
  target_include_directories(msolve INTERFACE ${MSOLVE_INCLUDE_DIR})
  target_link_libraries(msolve INTERFACE ${MSOLVE_LIBRARY} ${NEOGB_LIBRARY})
  set(MSOLVE_FOUND TRUE)
endif()

if(MSOLVE_FOUND)
  if(NOT MSOLVE_FIND_QUIETLY)
    MESSAGE(STATUS "Found MSolve: ${MSOLVE_INCLUDE_DIR}, ${MSOLVE_LIBRARY}, ${NEOGB_LIBRARY}")
  endif()
else()
  if(MSOLVE_FIND_REQUIRED)
    message(FATAL_ERROR "Could not find MSolve")
  endif()
endif()
