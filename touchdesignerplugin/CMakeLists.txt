cmake_minimum_required(VERSION 3.22.1)
project(weightedvoronoi)
set(CGAL_DO_NOT_WARN_ABOUT_CMAKE_BUILD_TYPE TRUE)

# add_compile_options(-Ofast)

# Use locally installed newer clang and libc++.
if(EXISTS /usr/local/bin/clang++)
  SET(CMAKE_CXX_COMPILER /usr/local/bin/clang++)
endif()
if(EXISTS /usr/local/bin/clang)
  SET(CMAKE_CC_COMPILER /usr/local/bin/clang)
endif()
set(CMAKE_CXX_STANDARD 23)

# Use LLVM libc++ instead of default-installed GNU libstdc++ to get
# the new ranges header with ::to.
set(CMAKE_CXX_FLAGS "-stdlib=libc++")
# Put the libc++ path in the executable so we don't need LD_LIBRARY_PATH.
# set(CMAKE_BUILD_RPATH "/usr/local/lib/x86_64-unknown-linux-gnu")
# The installed boost is old and uses a feature removed from C++17.
add_definitions("-D_LIBCPP_ENABLE_CXX17_REMOVED_UNARY_BINARY_FUNCTION")



set(CGAL_DATA_DIR ".")

#CGAL_Qt6 is needed for the drawing.
find_package(CGAL REQUIRED OPTIONAL_COMPONENTS Qt6)
find_package(Qt6 REQUIRED COMPONENTS Gui)
if (NOT CGAL_FOUND)
  message(FATAL_ERROR "CGAL not found")
endif ()
if(CGAL_Qt6_FOUND)
  #required to use basic_viewer
  add_definitions(-DCGAL_USE_BASIC_VIEWER -DQT6_NO_KEYWORDS)
else()
 message(FATAL_ERROR "qt6 not found")
endif()
#create the executable of the application

file(GLOB PROJECT_SRC
		"*.h"
		"*.hpp"
		"*.cpp"
	)
  
add_library(weightedvoronoi MODULE ${PROJECT_SRC})

set_target_properties(weightedvoronoi PROPERTIES LINKER_LANGUAGE CXX)
set_target_properties(weightedvoronoi PROPERTIES PREFIX "")
set_target_properties(weightedvoronoi PROPERTIES BUNDLE TRUE)
set_target_properties(weightedvoronoi PROPERTIES BUNDLE_EXTENSION "plugin")

if(CGAL_Qt6_FOUND)
  #link it with the required CGAL libraries
  target_link_libraries(weightedvoronoi PUBLIC CGAL::CGAL_Qt6)
  target_link_libraries(weightedvoronoi PUBLIC Qt6::Gui)
else()
  message(FATAL_ERROR "qt6 not found")
endif()
#end of the file
