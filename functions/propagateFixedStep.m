% propagateFixedStep.m — Fixed-step RK4 trajectory on a uniform grid.
% Starts from initialState and marches count epochs with constant step
% using rk4Step / j2Dynamics. Used to build truth and filter time grids
% that align with GNSS sampling (typically five-second intervals).
% Author: Pasquale Marzaioli

function history = propagateFixedStep(initialState, step, count, mu, j2, radius)
% Propagate a complete trajectory on the uniform fixed time grid.
history = zeros(6, count);
history(:, 1) = initialState;
for index = 2:count
    history(:, index) = rk4Step(history(:, index - 1), step, mu, j2, radius);
end
end
