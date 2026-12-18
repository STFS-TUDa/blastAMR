SetFactory("OpenCASCADE");
Box(1) = {0, 0, 0, 0.1, 0.1, 0.01};
Mesh.MeshSizeMin = 0.0065;
Mesh.MeshSizeMax = 0.0065;
Mesh.Algorithm3D = 1;
Mesh.Optimize = 1;
Mesh.OptimizeNetgen = 1;
e = 1e-6;
Physical Surface("movingWall") = Surface In BoundingBox{-e, 0.1-e, -e, 0.1+e, 0.1+e, 0.01+e};
Physical Surface("fixedWalls") = {Surface In BoundingBox{-e, -e, -e, e, 0.1+e, 0.01+e},
                                  Surface In BoundingBox{0.1-e, -e, -e, 0.1+e, 0.1+e, 0.01+e},
                                  Surface In BoundingBox{-e, -e, -e, 0.1+e, e, 0.01+e}};
Physical Surface("frontAndBack") = {Surface In BoundingBox{-e, -e, -e, 0.1+e, 0.1+e, e},
                                    Surface In BoundingBox{-e, -e, 0.01-e, 0.1+e, 0.1+e, 0.01+e}};
Physical Volume("internal") = {1};
