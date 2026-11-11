size = 0.1;

Point(1) = {0, 0, 0, size};
Point(2) = {0, 1, 0, size};
Point(3) = {1, 1, 0, size};
Point(4) = {0.5, 0, 0, size};

//+
Line(1) = {1, 2};
//+
Line(2) = {2, 3};
//+
Line(3) = {3, 4};
//+
Line(4) = {4, 1};
//+
Curve Loop(1) = {1, 2, 3, 4};
//+
Plane Surface(1) = {1};
//+
Physical Curve("Dirichlet", 5) = {4, 3, 2};
//+
Physical Curve("Neumann", 6) = {1};
//+
Physical Surface("Area", 7) = {1};


//Mesh.Algorithm = 8;//delquad
//Mesh.Algorithm3D=10;//Frontal Hex
//Mesh.RecombineAll = 1;//Apply recombination algorithm to all surfaces, ignoring per-surface spec
//Mesh.Recombine3DAll = 1;//Apply recombination3D algorithm to all volumes, ignoring per-volume spec
//Mesh.SubdivisionAlgorithm = 2;//Mesh subdivision algorithm (0=none, 1=all quadrangles, 2=all hexahedra)
//Mesh.ElementOrder = 1;
