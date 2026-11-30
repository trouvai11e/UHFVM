function [A, F] = treatBoundaryCondition(A, F, Mesh, PDE)
%% check boundary condition Type
if ~isfield(PDE, 'g_D')
    PDE.g_D = [];
end
if ~isfield(PDE, 'g_N')
    PDE.g_N = [];
end
if ~isfield(PDE, 'g_R')
    PDE.g_R = [];
 end

node = Mesh.node;
isBdNode = Mesh.isBdNode;

%% Neumann boundary condition

%% Robin boundary condition

%% Dirichlet boundary condition
if ~isempty(PDE.g_D)
    indnodes = 1 : size(node, 1);
    Dircnodes = indnodes(isBdNode(:, 2));
    A(Dircnodes, :) = 0;
    A(Dircnodes, Dircnodes) = eye(length(Dircnodes));
    F(Dircnodes, 1) = PDE.g_D(node(Dircnodes, :));
end

%% for rotating flow
if isfield(PDE, 'essbd')
    if isfield(PDE, 'essbdcond')
        cond = PDE.essbdcond(Mesh.node);
    else
        error("Check your PDE data for essential boundary condition along the slit!\n");
    end
    ind = (1:size(Mesh.node, 1))';
    A(ind(cond), :) = 0;
    A(ind(cond), ind(cond)) = eye(length(ind(cond)));
    F(ind(cond), :) = PDE.essbd(Mesh.node(ind(cond), :));
end

end