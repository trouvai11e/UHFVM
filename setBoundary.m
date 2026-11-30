function Mesh = setBoundary(Mesh, bdSettingCell)
%% SETBOUNDARY set type of boundary edges.
%
%  Type of bundary conditions:
%   - 1. Dirichlet
%   - 2. Neumann
%   - 3. Robin
% 
% OUTPUT:
%   - bdInfo.bdNode : all boundary nodes
%   - bdInfo.bdEdge : all boundary edegs
%   - bdInfo.isBdNode : 
%       - isBdNode(:, 1) : all logical values of all boundary nodes
%       - isBdNode(:, 2) : logical values of Dirichlet bundary conditions
%       - isBdNode(:, 3) : logical values of Neumann bundary conditions
%       - isBdNode(:, 4) : logical values of Robin bundary conditions
%
% EXAMPLE : 
%
% bdInfo = setboundary(mesh) or bdInfo = setboundary(mesh, {'Dirichlet'})
% set all boundary edges to Dirichlet Type
%
% bdInfo = setboundary(mesh, {'Neumann'}) and bdInfo = setboundary(mesh, {'Robin'})
% set all boundary edges to Neumann and Robin Type, respectively
%
% bdInfo = setboundary(mesh, {'Neumann', 'x == 0 | y == 1'}) set
% Neumann boundary condition on x=0 and y=1
%
% bdInfo = setboundary(mesh, {'Dirichlet', 'x==1 | x == -1', 'Neumann', 'y == 1 | y == -1'})
% set Dirichlet boundary condition on x=1 or x=-1 and Neumann boundary
% condition on y=1 or y=-1.
%
% bdInfo = setboundary(mesh, {'Dirichlet', 'x == 1 | x==-1', 'Neumann', 'y == 1', 'Robin',' y == -1'})
% set Dirichlet boundary condition on x=1 or x=-1 and Neumann boundary
% condition on y=1, and Robin boundary condition on y=-1.
%
% bdInfo = setboundary(mesh, {'Dirichlet', 'all', 'Neumann', 'y == 1'}) set
% Neumann boundary condition on y=1 and others are Dirichlet boundary condition.
%

node = Mesh.node;
% bdEdge = Mesh.bdEdge;
Mesh.isBdNode = Mesh.isBdNode(:, 1);
isBdNode = false(length(Mesh.isBdNode), 3);

if ~exist("bdSettingCell", "var")
    isBdNode(:, 1) = Mesh.isBdNode;
    Mesh.isBdNode = [Mesh.isBdNode, isBdNode];
    return;
end

nBdcell = size(bdSettingCell, 2);
if nBdcell == 1
    bdType = findbdtype(bdSettingCell{1});
    isBdNode(Mesh.isBdNode(:, 1), bdType) = true;
end
if nBdcell >= 2
    for i = 1 : nBdcell/2
        bdType = findbdtype(bdSettingCell{2*i-1});
        expr = bdSettingCell{2*i};
        if strcmp(expr, 'all')
            isBdNode(Mesh.isBdNode(:, 1), bdType) = true;
        else
            % x = (node(bdEdge(:, 1), 1) + node(bdEdge(:, 2), 1)) ./ 2;
            % y = (node(bdEdge(:, 1), 2) + node(bdEdge(:, 2), 2)) ./ 2;
            x = node(:, 1);
            y = node(:, 2);
            idx = eval(expr);
            isBdNode(idx, bdType) = true;
        end
    end
end

Mesh.isBdNode = [Mesh.isBdNode, isBdNode];
end

function bdType = findbdtype(bdstr)
switch bdstr
    case 'Dirichlet'
        bdType = 1;
    case 'Neumann'
        bdType = 2;
    case 'Robin'
        bdType = 3;
end

end