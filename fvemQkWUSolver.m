function [uh, condNum] = fvemQkWUSolver(Mesh, PDE, Option, omega)
if ~exist("omega", "var")
    omega = 1; % the weight of upstream element
end

Mesh = setBoundary(Mesh, PDE.bdSettingCell);

%% assemble diffusion matrix
L = fvemAssembleDiffusionTerm(Mesh, PDE, Option);

%% assemble convection matrix
C = fvemAssembleWUConvectionTerm(Mesh, PDE, Option, omega);

%% assemble right hand vector
F = fvemAssembleRHS(Mesh, PDE, Option);

%% treat boundary condition
A = L + C;
[AD, F] = treatBoundaryCondition(A, F, Mesh, PDE);

condNum = condest(AD);

%% output
uh = AD \ F;

end