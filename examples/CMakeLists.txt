set(EXAMPLES
  convex_hull_2d
  voronoi_diagram
  delaunay_triangulation
  kd_tree_search
  point_location
  shortest_path
)

foreach(exe ${EXAMPLES})
  add_executable(${exe} ${exe}.cpp)
  target_link_libraries(${exe} geom)
endforeach()
