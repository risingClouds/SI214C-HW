% =================================================================
% 0. INITIAL SETUP AND PARAMETERS
% =================================================================
L = 1;         % SPATIAL DOMAIN [0, L]
T_FINAL = 0.05; % FINAL TIME
DX = 0.05;     % SPATIAL STEP SIZE
DT = 0.001;    % TEMPORAL STEP SIZE
R = DT/(DX^2); % DIFFUSION NUMBER (R = 0.4)
N = L/DX;      % SPATIAL INTERVALS (Internal points: N-1)
J = T_FINAL/DT; % TOTAL TIME STEPS
X = 0:DX:L;    % SPATIAL GRID POINTS
T_PLOT = [0.001, 0.025, 0.05]; % Plot times for 2D comparison
U0 = @(x) 4*x.*(x>=0 & x<=0.5) + (4-4*x).*(x>0.5 & x<=1);
U_INIT = U0(X);
U_INIT([1,end]) = 0; 
PLOT_INDICES = round(T_PLOT/DT) + 1; % Plot time indices

% Initialize full solution matrices for 3D plotting (size: N+1 x J+1)
U_ALL_EXPL = zeros(length(X), J + 1);
U_ALL_IMPL = zeros(length(X), J + 1);
U_ALL_CN = zeros(length(X), J + 1);

U_ALL_EXPL(:, 1) = U_INIT; % Store t=0
U_ALL_IMPL(:, 1) = U_INIT;
U_ALL_CN(:, 1) = U_INIT;

% =================================================================
% 1. EXPLICIT METHOD CALCULATION
% =================================================================
U_EXPLICIT = U_INIT; 
U_EXPL_PLOT = zeros(length(X), length(T_PLOT)); % Pre-allocate 2D plot data
plot_idx = 1; 
for n = 1:J
    U_NEW = zeros(length(X), 1); 
    U_NEW([1,end]) = 0; % Boundary conditions
    
    % Internal points calculation
    for j = 2:length(X)-1
        U_NEW(j) = U_EXPLICIT(j) + R*(U_EXPLICIT(j-1) - 2*U_EXPLICIT(j) + U_EXPLICIT(j+1));
    end
    
    U_EXPLICIT = U_NEW; % Update solution
    U_ALL_EXPL(:, n + 1) = U_NEW; % Store full solution
    
    % Store 2D plot data
    if plot_idx <= length(T_PLOT) && n + 1 == PLOT_INDICES(plot_idx)
        U_EXPL_PLOT(:, plot_idx) = U_NEW;
        plot_idx = plot_idx + 1;
    end
end


% =================================================================
% 2. IMPLICIT METHOD CALCULATION
% =================================================================
U_IMPLICIT = U_INIT; 
N_INT = N - 1; % Internal points
% Construct tridiagonal matrix A
A = diag(1+2*R*ones(1,N_INT)) + ...
    diag(-R*ones(1,N_INT-1), 1) + ...
    diag(-R*ones(1,N_INT-1), -1);
U_IMPL_PLOT = zeros(length(X), length(T_PLOT)); % Pre-allocate 2D plot data
plot_idx = 1; 
for n = 1:J
    % Right-hand side B
    B = U_IMPLICIT(2:end-1); 
    B = B(:);
    U_INT = A \ B; % Solve the linear system
    
    % Update full solution
    U_NEW = [0; U_INT; 0]; 
    U_IMPLICIT = U_NEW; 
    U_ALL_IMPL(:, n + 1) = U_NEW; % Store full solution
    
    % Store 2D plot data
    if plot_idx <= length(T_PLOT) && n + 1 == PLOT_INDICES(plot_idx)
        U_IMPL_PLOT(:, plot_idx) = U_NEW;
        plot_idx = plot_idx + 1;
    end
end


% =================================================================
% 3. CRANK-NICOLSON METHOD CALCULATION
% =================================================================
U_CN = U_INIT; 
THETA = 0.5;
R_THETA = R * THETA;
R_ONE_MINUS_THETA = R * (1 - THETA); 
% Construct coefficient matrices
A_CN = diag(1+2*R_THETA*ones(1,N_INT)) + ...
       diag(-R_THETA*ones(1,N_INT-1), 1) + ...
       diag(-R_THETA*ones(1,N_INT-1), -1);
B_CN = diag(1-2*R_ONE_MINUS_THETA*ones(1,N_INT)) + ...
       diag(R_ONE_MINUS_THETA*ones(1,N_INT-1), 1) + ...
       diag(R_ONE_MINUS_THETA*ones(1,N_INT-1), -1);
       
U_CN_PLOT = zeros(length(X), length(T_PLOT)); % Pre-allocate 2D plot data
plot_idx = 1; 
for n = 1:J
    % RHS calculation
    RHS_Input = U_CN(2:end-1);
    RHS_Input = RHS_Input(:);
    RHS = B_CN * RHS_Input; 
    U_INT = A_CN \ RHS; % Solve the linear system
    
    % Update full solution
    U_NEW = [0; U_INT; 0]; 
    U_CN = U_NEW; 
    U_ALL_CN(:, n + 1) = U_NEW; % Store full solution
    
    % Store 2D plot data
    if plot_idx <= length(T_PLOT) && n + 1 == PLOT_INDICES(plot_idx)
        U_CN_PLOT(:, plot_idx) = U_NEW;
        plot_idx = plot_idx + 1;
    end
end


% =================================================================
% 4. FORMATTED OUTPUT: Center Point Values (x=0.5)
% =================================================================
% Determine the center point index (x=0.5)
Center_Idx = find(abs(X - 0.5) < 1e-6); 

fprintf('\n');
fprintf('========================================================================\n');
fprintf('   Center Point (x=0.5) Values Across Time\n');
fprintf('========================================================================\n');
% Print header
fprintf(' %-20s |', 'Method');
for t = 1:length(T_PLOT)
    fprintf(' t=%.3f    |', T_PLOT(t));
end
fprintf('\n');
fprintf('----------------------|------------|------------|------------\n');
% 1. Explicit Method
fprintf(' %-20s |', 'Explicit Method');
for t = 1:length(T_PLOT)
    u_val = U_EXPL_PLOT(Center_Idx, t);
    fprintf(' %.6f |', u_val);
end
fprintf('\n');
% 2. Implicit Method
fprintf(' %-20s |', 'Implicit Method');
for t = 1:length(T_PLOT)
    u_val = U_IMPL_PLOT(Center_Idx, t);
    fprintf(' %.6f |', u_val);
end
fprintf('\n');
% 3. Crank-Nicolson Method
fprintf(' %-20s |', 'Crank-Nicolson');
for t = 1:length(T_PLOT)
    u_val = U_CN_PLOT(Center_Idx, t);
    fprintf(' %.6f |', u_val);
end
fprintf('\n');
fprintf('========================================================================\n');
fprintf('\n');


% =================================================================
% 5. 2D PLOTS: Three Subplots
% =================================================================
figure('Position', [100, 100, 1200, 400])
titles = {'Explicit Method', 'Implicit Method', 'Crank-Nicolson'};
methods = {U_EXPL_PLOT, U_IMPL_PLOT, U_CN_PLOT}; 
for m = 1:3
    subplot(1,3,m)
    hold on
    
    % Plot initial condition
    plot(X, U_INIT, 'k--', 'LineWidth', 1.5, 'DisplayName', 't=0')
    
    % Plot solutions at plot times
    for t = 1:length(T_PLOT)
        plot(X, methods{m}(:,t), 'LineWidth', 2, ...
             'DisplayName', sprintf('t=%.3f', T_PLOT(t)))
    end
    
    title(titles{m}, 'FontSize', 12)
    xlabel('x')
    ylabel('u(x,t)')
    legend('Location', 'northeast')
    grid on
    xlim([0 L])
    ylim([-0.1 1.1*max(U_INIT)])
    hold off
end
sgtitle('Heat Equation Solutions (2D Time Slices) | \Delta x=0.05, \Delta t=0.001', ...
    'FontSize', 14, 'FontWeight', 'bold')


% =================================================================
% 6. 3D PLOTS: Three Subplots
% =================================================================
% Create time axis vector (including t=0)
Time_Axis = 0:DT:T_FINAL;

% Create meshgrid for 3D plot
[XX, TT] = meshgrid(X, Time_Axis);

% Prepare data and titles for looping
all_methods_3d = {U_ALL_EXPL, U_ALL_IMPL, U_ALL_CN};
titles_3d = {'Explicit Method', 'Implicit Method', 'Crank-Nicolson'};

figure('Position', [100, 100, 1200, 450]); % Adjust figure size for 3 subplots

for m = 1:3
    subplot(1, 3, m);
    
    % The solution matrix must be transposed: surf(X, Y, Z')
    surf(XX, TT, all_methods_3d{m}', 'EdgeColor', 'none'); 
    
    colormap(jet); 
    
    % Set labels and title for the current subplot
    title(titles_3d{m}, 'FontSize', 12);
    xlabel('Spatial Position (x)');
    ylabel('Time (t)');
    zlabel('Temperature u(x,t)');
    
    % Set consistent Z-limits for better comparison
    zlim([min(U_INIT) 1.1 * max(U_INIT)]); 
    
    view(3); % Set 3D view
    grid on;
    
    % Optionally add a color bar to one subplot for reference
    if m == 3
         colorbar('Location', 'southoutside');
    end
end

% Add a shared title for the entire subplot grid
sgtitle('Comparison of 1D Heat Equation Solutions (3D Surface)', ...
    'FontSize', 14, 'FontWeight', 'bold');