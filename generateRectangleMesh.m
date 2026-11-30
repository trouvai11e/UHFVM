function Mesh = generateRectangleMesh(Option, h)
%% generate a rectangle mesh

% check input arguments
if ~isfield(Option, 'square')
    Option.square = [0, 1, 0, 1];
end
if ~isfield(Option, 'nQk')
    Option.nQk = 2;
end
if ~isfield(Option, 'partitionType')
    Option.partitionType = 'LG'; % LG or ES
end
if ~exist("h", "var") || h < 0 || h > 1
    error("Please check the input argument h!!!");
end

%% generate nodes
k = Option.nQk;
x0 = Option.square(1); x1 = Option.square(2); 
y0 = Option.square(3); y1 = Option.square(4);

if strcmp(Option.partitionType, 'ES') % equipartition-stress points
    % [X, Y] = meshgrid(x0:h/k:x1, y0:h/k:y1);  
    refpts = 0 : h/k : 1;
    X = (x1 - x0) * refpts + x0;
    Y = (y1 - y0) * refpts + y0;
    [X, Y] = meshgrid(X, Y);
    node = [X(:), Y(:)];
    % generate optimal stress dual points
    if k == 3
        ek = [-sqrt(5)/3, 0, sqrt(5)/3]';
    elseif k == 4
        ek = [-sqrt((15+sqrt(145))/40), -sqrt((15-sqrt(145))/40),...
            sqrt((15-sqrt(145))/40), sqrt((15+sqrt(145))/40)]';
    elseif k == 5
        ek = [-sqrt(7/15+8*sqrt(7)/75), -sqrt(7/15-8*sqrt(7)/75), 0,...
            sqrt(7/15-8*sqrt(7)/75), sqrt(7/15+8*sqrt(7)/75)]';
    else
        ek = JacobiGQ(0, 0, k-1);
    end
    ek = 0.5 * ek + 0.5; % map ek to interval [0, 1]
elseif strcmp(Option.partitionType, 'LG') % Lobatto-Gauss points
    % xdirection = x0 : h : x1;
    % ydirection = y0 : h : y1;
    % LobattoPts = JacobiGL(0, 0, k);
    % xtemp = (xdirection(2:end) - xdirection(1:end-1)) / 2 .* LobattoPts...
    %     + (xdirection(2:end) + xdirection(1:end-1)) / 2;
    % ytemp = (ydirection(2:end) - ydirection(1:end-1)) / 2 .* LobattoPts...
    %     + (ydirection(2:end) + ydirection(1:end-1)) / 2;
    % xdirection = unique(xtemp(:));
    % ydirection = unique(ytemp(:));
    % [X, Y] = meshgrid(xdirection, ydirection);
    refpts = 0 : h : 1;
    LobattoPts = JacobiGL(0, 0, k);
    refpts = (refpts(2:end) - refpts(1:end-1)) / 2 .* LobattoPts(1:end-1)...
        + (refpts(2:end) + refpts(1:end-1)) / 2;
    refpts = [refpts(:); 1];
    X = (x1 - x0) * refpts + x0;
    Y = (y1 - y0) * refpts + y0;
    [X, Y] = meshgrid(X, Y);
    node = [X(:), Y(:)];
    % generate Gauss dual points
    ek = JacobiGQ(0, 0, k-1);
    ek = 0.5 * ek + 0.5;
else
    error("The argument partitionType is wrong!!!");
end

%% Generate elements
Ndof = size(node, 1);
nrows = size(X, 1);
indstartsnode = reshape(1:Ndof, nrows, nrows);
indstartsnode = indstartsnode(1 : k : nrows-1, 1 : k : nrows - 1);
indstartsnode = indstartsnode(:);

indelem = zeros(k+1, k+1);
auxindelem = 0:k;
for i = 0 : k
    indelem(i+1, :) = i * nrows + auxindelem;
end

% rearranged order of elem, see also generateQuadrilateralRefBasis.m
ii = [1, k+1, 1, k+1, 2:k, repmat(k+1, 1, k-1), sort(2:k,'descend'), ones(1, k-1)];
jj = [1, 1, k+1, k+1, ones(1, k-1), 2:k, repmat(k+1, 1, k-1), sort(2:k,'descend')];
id = sub2ind([k+1, k+1], ii, jj);
inpts = reshape(1:(k+1)^2, k+1, k+1);
inpts(1, :) = []; inpts(end, :) = [];
inpts(:, 1) = []; inpts(:, end) = [];
inpts = inpts(:);
id = [id, inpts'];
indelem = indelem(id);
elem = indstartsnode + indelem;

%% find boundary edges
NT = size(elem, 1);
bottomEdges = zeros(NT * k, 2);
leftEdges = zeros(NT * k, 2);
topEdges = zeros(NT * k, 2);
rightEdges = zeros(NT * k, 2);
if k >= 2
    for i = 1 : k-2
        bottomEdges(NT*i+1 : NT*(i+1), :) = elem(:, [4+i, 4+i+1]);
        leftEdges(NT*i+1 : NT*(i+1), :) = elem(:, [4+k-1+i, 4+k+i]);
        topEdges(NT*i+1 : NT*(i+1), :) = elem(:, [4+(k-1)*2+i, 4+(k-1)*2+i+1]);
        rightEdges(NT*i+1 : NT*(i+1), :) = elem(:, [4+(k-1)*3+i, 4+(k-1)*3+i+1]);
    end
    bottomEdges([1:NT, NT*(k-1)+1:NT*k], :) = [elem(:, [1, 5]); elem(:, [4+k-1, 2])];
    rightEdges([1:NT, NT*(k-1)+1:NT*k], :) = [elem(:, [2, 4+k]); elem(:, [4+(k-1)*2, 4])];
    topEdges([1:NT, NT*(k-1)+1:NT*k], :) = [elem(:, [4, 4+(k-1)*2+1]); elem(:, [4+(k-1)*3, 3])];
    leftEdges([1:NT, NT*(k-1)+1:NT*k], :) = [elem(:, [3, 4+(k-1)*3+1]); elem(:, [4+(k-1)*4, 1])];
    totalEdge = [bottomEdges; rightEdges; topEdges; leftEdges];
else
    totalEdge = [elem(:, [1, 2]); elem(:, [2, 4]); elem(:, [4, 3]); elem(:, [3, 1])];
end
totalEdge = sort(totalEdge, 2);
[i, j, v] = find(sparse(totalEdge(:, 1), totalEdge(:, 2), 1));
bdEdge = [i(v == 1), j(v == 1)];
isBdNode = false(Ndof, 1);
isBdNode(bdEdge) = true;
bdNode = find(isBdNode);

%% Output
Mesh.node = node;
Mesh.elem = elem;
Mesh.h = h;
Mesh.ek = ek;
Mesh.bdEdge = bdEdge;
Mesh.bdNode = bdNode;
Mesh.isBdNode = isBdNode;
Mesh.meshType = Option.partitionType;

end