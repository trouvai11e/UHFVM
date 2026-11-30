function [L, DL] = generateLagrangeInterpolation(xi, ipts)
%% generate arbitrary order Lagrange interpolation
% Inputs:
%   - xi : variable points
%   - ipts : interpolation points which is [x0 x1 x2 ... xn]
%

nxi  = length(xi);
npts = length(ipts);
L = zeros(nxi, npts);
DL = zeros(nxi, npts);

for k = 1 : npts
    Lcomipts = ipts(:);
    Lcomipts(k) = [];
    Lcomipts = Lcomipts';
    denominator = prod(ipts(k) - Lcomipts, 2);

    L(:, k) = prod(xi(:) - Lcomipts, 2) / denominator;
    for i = 1 : npts-1
        DLcomipts = Lcomipts(:);
        DLcomipts(i) = [];
        DLcomipts = DLcomipts';
        if isempty(DLcomipts)
            DL(:, k) = 1 / denominator;
        else
            DL(:, k) = DL(:, k) + prod(xi(:) - DLcomipts, 2) / denominator;
        end
    end
end

end