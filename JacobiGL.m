function points = JacobiGL(alpha, beta, N)
% compute the N'th order Gauss-Lobatto quadrature points
% it will generate N+1 points

points = zeros(N+1, 1);
if N == 1
    points(1) = -1;
    points(2) = 1;
    return;
end

[GQpts, ~] = JacobiGQ(alpha+1, beta+1, N-2);
points = [-1, GQpts', 1]';

end