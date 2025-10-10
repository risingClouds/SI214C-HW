L = 1;         % SPATIAL DOMAIN [0, L]
T_FINAL = 0.05; % FINAL TIME
DX = 0.05;     % SPATIAL STEP SIZE
DT = 0.001;    % TEMPORAL STEP SIZE
R = DT/(DX^2); % DIFFUSION NUMBER

N = L/DX;      % SPATIAL INTERVALS (INTERNAL POINTS: N-1)
J = T_FINAL/DT; % TOTAL TIME STEPS
X = 0:DX:L;    % SPATIAL GRID POINTS
T_PLOT = [0.001, 0.025, 0.05]; % PLOT TIMES IN PROBLEM1

U0 = @(x) 4*x.*(x>=0 & x<=0.5) + (4-4*x).*(x>0.5 & x<=1);
U_INIT = U0(X);

U_INIT([1,end]) = 0; 

U_EXPLICIT = U_INIT; % Initialize solution vector (COLUMN VECTOR)
PLOT_INDICES = round(T_PLOT/DT) + 1; % Plot time indices
U_EXPL_PLOT = zeros(length(X), length(T_PLOT)); % Pre-allocate plot data (COLUMN-major)

plot_idx = 1; 
for n = 1:J
    U_NEW = zeros(length(X), 1); % New column vector
    U_NEW([1,end]) = 0; % Boundary conditions
    
    % Internal points calculation
    for j = 2:length(X)-1
        U_NEW(j) = U_EXPLICIT(j) + R*(U_EXPLICIT(j-1) - 2*U_EXPLICIT(j) + U_EXPLICIT(j+1));
    end
    
    U_EXPLICIT = U_NEW; % Update solution
    
    % Store plot data
    if n+1 == PLOT_INDICES(plot_idx)
        U_EXPL_PLOT(:, plot_idx) = U_NEW;
        plot_idx = plot_idx + 1;
        if plot_idx > length(T_PLOT)
            break;
        end
    end
end

U_IMPLICIT = U_INIT; % Initialize solution vector (COLUMN VECTOR)

% Construct tridiagonal matrix
N_INT = N - 1; % Internal points
A = diag(1+2*R*ones(1,N_INT)) + ...
    diag(-R*ones(1,N_INT-1), 1) + ...
    diag(-R*ones(1,N_INT-1), -1);

U_IMPL_PLOT = zeros(length(X), length(T_PLOT)); % Pre-allocate plot data (COLUMN-major)
plot_idx = 1; 
for n = 1:J
    % The right-hand side B is the internal points of U_IMPLICIT
    B = U_IMPLICIT(2:end-1); % B is already a column vector, no transpose needed
    B = B(:);
    U_INT = A \ B; % U_INT is a column vector
    
    % Update full solution
    U_NEW = [0; U_INT; 0]; % U_NEW is a column vector
    U_IMPLICIT = U_NEW; % U_IMPLICIT remains a column vector
    
    % Store plot data
    if n+1 == PLOT_INDICES(plot_idx)
        U_IMPL_PLOT(:, plot_idx) = U_NEW;
        plot_idx = plot_idx + 1;
        if plot_idx > length(T_PLOT)
            break;
        end
    end
end

U_CN = U_INIT; % Initialize solution vector (COLUMN VECTOR)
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
       
U_CN_PLOT = zeros(length(X), length(T_PLOT)); % Pre-allocate plot data (COLUMN-major)
plot_idx = 1; 
for n = 1:J
    % RHS uses the internal points of U_CN (column vector)
    RHS_Input = U_CN(2:end-1);
    RHS_Input = RHS_Input(:);
    RHS = B_CN * RHS_Input; % RHS is a column vector
    U_INT = A_CN \ RHS; % U_INT is a column vector
    
    % Update full solution
    U_NEW = [0; U_INT; 0]; % U_NEW is a column vector
    U_CN = U_NEW; % U_CN remains a column vector
    
    % Store plot data
    if n+1 == PLOT_INDICES(plot_idx)
        U_CN_PLOT(:, plot_idx) = U_NEW;
        plot_idx = plot_idx + 1;
        if plot_idx > length(T_PLOT)
            break;
        end
    end
end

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
sgtitle('Heat Equation Solutions (\Delta x=0.05, \Delta t=0.001)', ...
    'FontSize', 14, 'FontWeight', 'bold')