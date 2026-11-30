function uh = fvemQkSolver(Mesh, PDE, Option)

Mesh = setBoundary(Mesh, PDE.bdSettingCell);

%% assemble diffusion matrix
L = fvemAssembleDiffusionTerm(Mesh, PDE, Option);

%% assemble convection matrix
C = fvemAssembleConvectionTerm(Mesh, PDE, Option);

%% assemble reaction matrix
M = fvemAssembleReactionTerm(Mesh, PDE, Option);

%% assemble right hand vector
F = fvemAssembleRHS(Mesh, PDE, Option);

%% treat boundary condition
A = L + C + M;
[AD, F] = treatBoundaryCondition(A, F, Mesh, PDE);

%% output
uh = AD \ F;

end