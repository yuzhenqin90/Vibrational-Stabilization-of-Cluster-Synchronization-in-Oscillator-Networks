close all
% Parameters
alpha = 0.05;   % Scaling factor for W11
beta = 1;    % Scaling factor for W22
gamma = 3; % Coupling between clusters

% Define submatrices
W11 = alpha * [0 1 2 3; 1 0 1 0; 2 2 0 1; 3 0 1 0];
W22 = beta * [0 1 0 1; 1 0 1 0; 0 1 0 1; 1 0 1 0];
W12 = gamma * [1 0 0 0; 0 1 0 0; 0 0 1 0; 0 0 0 1];
W21 = W12; % W12 and W21 are the same

% Combine submatrices into full adjacency matrix W
W = [W11 W12; W21 W22];

% Number of oscillators
N = size(W, 1);

% Natural frequencies (can be random or predefined)
omega = [ones(4,1); 10*ones(4,1)]; % Random frequencies between 0 and 2*pi

% Initial phases (randomly distributed)
theta0 = rand(N, 1) * .2 ;

% Time span for the simulation
tspan = [0 150];

% Define the system of ODEs for the Kuramoto model
kuramoto_ode = @(t, theta) kuramoto_ode_func(t, theta, omega, W);
kuramoto_ode_ctr = @(t, theta) kuramoto_ode_func_controlled(t, theta, omega, W);


% Solve the system using ode45
options_ode = odeset('RelTol',1e-10,'AbsTol',1e-10);
[t, theta] = ode45(kuramoto_ode, tspan, theta0,options_ode);
[t1, theta1] = ode45(kuramoto_ode_ctr, tspan, theta0,options_ode);

% Plot the results
figure;
plot(t, theta(:,1)-theta(:,2),t, theta(:,5)-theta(:,6));
figure;
plot(t1, theta1(:,1)-theta1(:,2),t1, theta1(:,5)-theta1(:,6));
xlabel('Time');
ylabel('Phase (radians)');
title('Kuramoto Oscillators Phase Dynamics');
% legend(arrayfun(@(i) sprintf('Oscillator %d', i), 1:N, 'UniformOutput', false));

function dtheta = kuramoto_ode_func(~, theta, omega, A)
    N = length(theta); % Number of oscillators
    dtheta = zeros(N, 1); % Initialize the derivative vector
    
    for i = 1:N
        % Compute the sum of interactions for the i-th oscillator
        interaction_sum = 0;
        for j = 1:N
            interaction_sum = interaction_sum + A(i, j) * sin(theta(j) - theta(i));
        end
        % Update the derivative for the i-th oscillator
        dtheta(i) = omega(i) + interaction_sum;
    end
end

function dtheta = kuramoto_ode_func_controlled(t, theta, omega, A)
    N = length(theta); % Number of oscillators
    dtheta = zeros(N, 1); % Initialize the derivative vector
    epsilon=0.01; % set the frequency of the vibrations
    V1=[0  0 0 -1/epsilon*sin(sqrt(2)*t/epsilon)
        1/epsilon*sin(t/epsilon) 0 0 0
       -1/epsilon*sin(t/epsilon) 0 0 0
        0 0 1/epsilon*sin(sqrt(2)*t/epsilon) 0];
    V2=zeros(4);
    A1= A+[V1 zeros(4);zeros(4) V2];
    for i = 1:N
        % Compute the sum of interactions for the i-th oscillator
        interaction_sum = 0;
        for j = 1:N
            interaction_sum = interaction_sum + A1(j, i) * sin(theta(j) - theta(i));
        end
        % Update the derivative for the i-th oscillator
        dtheta(i) = omega(i) + interaction_sum;
    end
end
