% Quantum Monte Carlo simulation of a two-level atom
clear; clc;
close all
% Parameters
gamma = 5.2e6;
%gamma=1;
% Decay rate
Omega = 1*gamma;          % Rabi frequency
dt = 0.01/gamma;          % Time step
T = 20/gamma;             % Total time
steps = round(T/dt);
Ntraj = 1000;       % Number of trajectories

% Operators
sigma_minus = [0 1; 0 0];
sigma_plus  = [0 0; 1 0];
identity    = eye(2);

% Collapse operator
C = sqrt(gamma) * sigma_minus;

% Hamiltonian (RWA)
H = (Omega/2) * (sigma_plus + sigma_minus);
H_eff = H - 1i * (C' * C) / 2;
% Initial state: excited state |e> = [0;1]
psi0 = [1; 0];

% Observable: excited state population
excited_pop_all = zeros(Ntraj, steps);
ground_pop_all = zeros(Ntraj, steps);


for traj = 1:Ntraj
    psi = psi0;
    
    for t = 1:steps
        % Non-unitary evolution
        psi_next = psi - 1i * dt * H_eff * psi;
        
        % Normalize and compute norm squared
        norm2 = psi_next' * psi_next;
        % Decide if a jump occurs
        if rand < 1 - norm2
            %display('Quantum jump')
            psi = C * psi;
            psi = psi / norm(psi);
        else
            % No jump, normalize the state
            psi = psi_next / sqrt(norm2);
        end
        % Record excited state population
        excited_pop_all(traj, t) = abs(psi(2))^2;
        % Record ground state population
        ground_pop_all(traj, t) = abs(psi(1))^2;
    end
end
% Averaging over all trajectories
avg_excited_pop = mean(excited_pop_all, 1);
avg_ground_pop = mean(ground_pop_all, 1);
% Time axis
time = dt * (1:steps);

% Plotting
figure;
plot(time*gamma, avg_excited_pop,'k', 'LineWidth', 1);
hold on
plot(time*gamma, avg_ground_pop,'r', 'LineWidth', 1);

xlabel('Time');
ylabel('Excited State Population');
title('Quantum Monte Carlo Simulation of Two-Level Atom');
grid on;
