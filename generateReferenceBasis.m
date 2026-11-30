function [phi, Dphi] = generateReferenceBasis(pts, k, meshType)
%% generate basis function of quadrilateral partition on reference element [0, 1] * [0, 1]

xi = pts(:, 1);
eta = pts(:, 2);
npts = length(xi);
phi = zeros(npts, (k+1)^2);
Dphi = zeros(npts, 2, (k+1)^2);

if ~exist("meshType", "var")
    meshType = 'ES';
end
if strcmp(meshType, 'ES')
    ipts = linspace(0, 1, k+1);
elseif strcmp(meshType, 'LG')
    ipts = JacobiGL(0, 0, k);
    ipts = 0.5 * ipts + 0.5;
end
[Nxi, DNxi] = generateLagrangeInterpolation(xi, ipts);
[Neta, DNeta] = generateLagrangeInterpolation(eta, ipts);

for jeta = 1 : k+1
    for ixi = 1 : k+1
        ind = (jeta - 1) * (k + 1) + ixi;
        phi(:, ind) = Nxi(:, ixi) .* Neta(:, jeta);
        Dphi(:, :, ind) = [DNxi(:, ixi) .* Neta(:, jeta), Nxi(:, ixi) .* DNeta(:, jeta)];
    end
end

% rearrange order of phi and Dphi
% such that four vertices in first,
% bottom side, right side, top side and left side are arranged
% counterclockwise,
% finally interior points
ii = [1, k+1, 1, k+1, 2:k, repmat(k+1, 1, k-1), sort(2:k,'descend'), ones(1, k-1)];
jj = [1, 1, k+1, k+1, ones(1, k-1), 2:k, repmat(k+1, 1, k-1), sort(2:k,'descend')];
id = sub2ind([k+1, k+1], ii, jj);
inpts = reshape(1:(k+1)^2, k+1, k+1);
inpts(1, :) = []; inpts(end, :) = [];
inpts(:, 1) = []; inpts(:, end) = [];
inpts = inpts(:);
id = [id, inpts'];
phi = phi(:, id);
Dphi = Dphi(:, :, id);

end