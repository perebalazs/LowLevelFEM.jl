//+ LowLevelFEM
//+
SetFactory("OpenCASCADE");
//+
Cylinder(1) = {0, 0, 0, 0, 0, 100, 10, 2*Pi};
//+
Box(2) = {-5, -5, 100, 10, 10, 100};
//+
Cylinder(3) = {-5, 0, 190, 10, 0, 0, 3, 2*Pi};
//+
BooleanDifference{ Volume{2}; Delete; }{ Volume{3}; Delete; }
//+
Coherence;
//+
MeshSize {:} = 2;
//+
Mesh.ElementOrder=2;
//+
Mesh 3;

//+
Physical Volume("body", 34) = {1, 2};
//+
Physical Surface("supp", 35) = {19};
//+
Physical Surface("hole", 36) = {15, 10};
