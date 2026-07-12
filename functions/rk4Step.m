% rk4Step.m — One fixed-step classical Runge-Kutta stage.
% Advances a (possibly multi-column) Cartesian state by one time step
% under j2Dynamics. Classical RK4 Butcher weights are
%   x_{n+1} = x_n + h (k1 + 2 k2 + 2 k3 + k4) / 6,
% with stages evaluated at the start, midpoints, and end of the interval.
% Author: Pasquale Marzaioli

function nextState = rk4Step(state, step, mu, j2, equatorialRadius)
% Advance one fixed interval with the fourth-order Runge-Kutta method.
k1 = j2Dynamics(state, mu, j2, equatorialRadius);
k2 = j2Dynamics(state + step * k1 / 2, mu, j2, equatorialRadius);
k3 = j2Dynamics(state + step * k2 / 2, mu, j2, equatorialRadius);
k4 = j2Dynamics(state + step * k3, mu, j2, equatorialRadius);
nextState = state + step * (k1 + 2 * k2 + 2 * k3 + k4) / 6;
end
