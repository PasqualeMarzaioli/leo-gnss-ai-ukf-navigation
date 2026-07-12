% j2Dynamics.m — Earth point-mass + J2 state derivative.
% Returns the 6-by-N time derivative of Cartesian ECI state under a
% Keplerian central force plus the first zonal harmonic (J2).
% Physics: a_2body = -mu r / r^3. The J2 acceleration in ECI is
%   a_J2 = (3/2) J2 mu Re^2 / r^5 * [(5 z^2/r^2 - 1) x;
%                                    (5 z^2/r^2 - 1) y;
%                                    (5 z^2/r^2 - 3) z].
% Vectorized over columns so the UKF can evaluate all sigma points at once.
% Author: Pasquale Marzaioli

function derivative = j2Dynamics(state, mu, j2, equatorialRadius)
% Evaluate Earth point-mass and J2 acceleration in the inertial frame.
position = state(1:3, :);
radius = vecnorm(position, 2, 1);
zRatioSquared = (position(3, :) ./ radius).^2;
j2Factor = 1.5 * j2 * mu * equatorialRadius^2 ./ radius.^5;
acceleration = -mu * position ./ radius.^3 + j2Factor .* [ ...
    position(1, :) .* (5 * zRatioSquared - 1); ...
    position(2, :) .* (5 * zRatioSquared - 1); ...
    position(3, :) .* (5 * zRatioSquared - 3)];
derivative = [state(4:6, :); acceleration];
end
