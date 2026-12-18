SetFactory("OpenCASCADE");
Rectangle(1) = {0, 0, 0, 1, 1};
Mesh.MeshSizeMin = 0.1;
Mesh.MeshSizeMax = 0.1;
out[] = Extrude {0, 0, 0.1} { Surface{1}; Layers{1}; Recombine; };
e = 1e-5;
Physical Surface("movingWall") = Surface In BoundingBox{-e, 1-e, -e, 1+e, 1+e, 0.1+e};
Physical Surface("fixedWalls") = {Surface In BoundingBox{-e, -e, -e, e, 1+e, 0.1+e},
                                  Surface In BoundingBox{1-e, -e, -e, 1+e, 1+e, 0.1+e},
                                  Surface In BoundingBox{-e, -e, -e, 1+e, e, 0.1+e}};
Physical Surface("frontAndBack") = {Surface In BoundingBox{-e, -e, -e, 1+e, 1+e, e},
                                    Surface In BoundingBox{-e, -e, 0.1-e, 1+e, 1+e, 0.1+e}};
Physical Volume("internal") = {out[1]};
