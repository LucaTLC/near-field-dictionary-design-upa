function [G_best,xi_best,alpha_best,nmse_opt_best] = function_compute_proposed_grid_fixed_size(Q,tol,lambda,delta_H,M_H,delta_V,M_V,b,H_nmse_opt,xi_min,xi_max,numberOfXi,R_min,R_max,varargin)
% [G_best, xi_best, alpha_best, nmse_opt_best] = ...
% function_compute_proposed_grid_fixed_size( ...
%     Q, tol, lambda, delta_H, M_H, delta_V, M_V, b, ...
%     H_nmse_opt, xi_min, xi_max, numberOfXi, R_min, R_max, varargin)
%
% COMPUTE_PROPOSED_GRID_FIXED_SIZE
% Computes a near-field dictionary of approximately fixed size Q using the
% design proposed in:
%
%   L. Antonelli, A. A. D'Amico, and L. Sanguinetti,
%   "A Novel Near-Field Dictionary Design for Hybrid MIMO with Uniform
%   Planar Arrays."
%
% Given a target dictionary size Q, the function searches over a set of
% candidate values of the design parameter xi. For each candidate xi, it
% determines the corresponding value of alpha such that the resulting
% dictionary size is approximately equal to Q. The dictionary achieving
% the minimum NMSE_opt is returned.
%
% ALGORITHM OVERVIEW
% ------------------
% 1. Generate a set of candidate values for xi.
% 2. For each candidate xi:
%      a) Compute alpha such that the dictionary size is approximately Q.
%      b) Generate the corresponding near-field grid.
%      c) Compute NMSE_opt according to (54).
% 3. Select the grid that satisfies the size constraint and minimizes NMSE_opt.
%
% INPUTS
% ------
% Q
%     Target dictionary size (number of codewords).
%
% tol
%     Relative tolerance on the dictionary size. The actual dictionary
%     size Q_real satisfies
%
%         (1 - tol)*Q <= Q_real <= (1 + tol)*Q.
%
% lambda
%     Carrier wavelength [m].
%
% delta_H
%     Horizontal antenna spacing (along the y-axis) [m].
%
% M_H
%     Number of antenna elements along the horizontal dimension.
%
% delta_V
%     Vertical antenna spacing (along the z-axis) [m].
%
% M_V
%     Number of antenna elements along the vertical dimension.
%
% b
%     Height offset between the BS and the reference plane containing the
%     user locations [m].
%
% H_nmse_opt
%     Channel matrix used to compute NMSE_opt in (54).
%     Let M denote the total number of antennas and K the number of user
%     locations. Then:
%
%         size(H_nmse_opt) = [M x K].
%
% xi_min
%     Minimum value of design parameter xi [m^-1]
%
% xi_max
%     Maximum value of design parameter xi [m^-1]. xi_max must satisfy (47).
%
% numberOfXi
%     Number of candidate xi values considered in the search. Candidates
%     values of xi are selected as logspace(log10(xi_min),log10(xi_max),numberOfXi).
%
% R_min
%     Minimum Euclidean distance from the BS [m].
%
% R_max
%     Maximum Euclidean distance from the BS [m].
%
% varargin
%     Optional specification of a planar horizontal coverage region.
%     When provided, grid points are generated only within the specified
%     region:
%
%         {rho_min, rho_max, phi_min, phi_max}
%
%     where:
%         rho_min : minimum radial distance [m]
%         rho_max : maximum radial distance [m]
%         phi_min : minimum azimuth angle [rad]
%         phi_max : maximum azimuth angle [rad]
%
% OUTPUTS
% -------
% G_best
%     Near-field grid associated with the minimum NMSE_opt.
%     Size: [3 x Q_real], where Q_real satisfies the tolerance constraint.
%
% xi_best
%     Optimal value of the design parameter xi.
%
% alpha_best
%     Optimal value of the design parameter alpha.
%
% nmse_opt_best
%     Minimum value of NMSE_opt as defined in (54).

%% Sanity check: is xi_min < xi_max?
if(xi_min > xi_max)
    error('The minimum value of xi must be lower than its maximum value \n\n')
end

%% Sanity check: is (47) satisfied?
M = M_H*M_V;
L_V = (M_V-1)*delta_V; % Vertical array aperture
if(L_V ~= 0) % Maximum value of xi that satisfies (47)
    if(xi_max > 1/10 * lambda/L_V^2)
        error(['To satisfy (47), xi_max must be lower than ',num2str(1/10 * lambda/L_V^2),'\n\n']);
    end
end

%% (Optional) Specific coverage region:
if nargin >= 17
    rho_min = varargin{1};
    rho_max = varargin{2};
    phi_min = varargin{3};
    phi_max = varargin{4};
end

%% Computing antenna positions
antennaPositions = function_compute_antenna_positions(M_H,M_V,delta_H,delta_V,lambda); % antenna positions

%% Step 1: Generate a set of candidate values for xi.
xi_vec = logspace(log10(xi_min),log10(xi_max),numberOfXi);

G_vec = cell(numberOfXi,1);
Q_real_vec = zeros(numberOfXi,1);
alpha_vec = zeros(numberOfXi,1);
nmse_opt_vec = ones(numberOfXi,1);
G_best = []; nmse_opt_best = 1;
for xx = 1 : numberOfXi % Loop on design parameter xi
        xi = xi_vec(xx);

        fprintf(['Computing the proposed grid ... (',num2str(xx), ' / ', num2str(numberOfXi),')\n\n']);

        %% Step 2a and 2b. For each candidate xi:
        %           a) Compute alpha such that the dictionary size is approximately Q.
        %           b) Generate the corresponding near-field grid.
        [G,alpha] = fucntion_compute_proposed_grid_fixed_size_fixed_xi(Q,tol,xi,lambda,delta_H,M_H,delta_V,M_V,b,R_min,R_max,rho_min,rho_max,phi_min,phi_max);
            Q_real = size(G,2);
            G_vec{xx} = G; Q_real_vec(xx) = Q_real; alpha_vec(xx) = alpha;
            W = function_compute_LoS_channel(lambda,antennaPositions,G);
                W = exp(1j*angle(W)) / sqrt(M); % Normalization
  
        %% Step 2c. For each candidate xi:
        %            c) Compute NMSE_opt according to (54).
        nmse_opt = function_compute_nmse_opt(W,H_nmse_opt);
        nmse_opt_vec(xx) = nmse_opt;
        
        %% Step 3. Select the grid that satisfies the size constraint
        %%         and minimizes NMSE_opt.
        if(Q_real >= (1-tol)*Q && Q_real <= (1+tol)*Q)
            if (nmse_opt < nmse_opt_best)
                nmse_opt_best = nmse_opt;
                G_best = G;
                xi_best = xi;
                alpha_best = alpha;
            end
        end
end

%% If no grid that satisfies the required size is found,
%% the one with the closest size is returned instead
if isempty(G_best)
    [~,xx_closest] = min(abs(Q-Q_real_vec));
        G_best = G_vec{xx_closest};
        Q_best = size(G_best,2);
        xi_best = xi_vec(xx_closest);
        alpha_best = alpha_vec(xx_closest);
        nmse_opt_best = nmse_opt_vec(xx_closest);
        warning(['No grid of size Q = %d was found within the specified ', ...
             'tolerance (tol = %g).\n', ...
             'The closest available grid, with size Q = %d, has been ', ...
             'returned instead.\n', ...
             'If the returned size is too large, consider increasing ', ...
             'xi in accordance with (47).\n', ...
             'If the returned size is too small, consider decreasing xi.\n'], ...
             Q, tol, Q_best);

end
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% FUNCTIONS %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function antennaPositions = function_compute_antenna_positions(Mh,Mv,dh,dv,lambda)
%
% antennaPositions = function_compute_antenna_positions(Mh,Mv,dh,dv,A,lambda)
%
% This functions generate the antenna positions of a uniform array, which
% can be either ULA or UPA. Set Mh = 1 or Mv = 1 for ULA.

M = Mh*Mv; % Total antennas number

% Empty array error
if (M == 0)
    error('The array must contain one antenna at least');
else
    % ULA case handler
    if (Mh == 1)
        dh = 0;
    end
    if (Mv == 1)
        dv = 0;
    end

    antennaSpacing = [dh,dv]; % Antenna spacing vector (between centers)
    if (any(antennaSpacing<(lambda/2) & antennaSpacing>0))
        disp('WARNING: antennaSpacing is below half-wavelength');
    end

    % antennaOffset makes sure that the array is centered in O = [0,0,0]
    antennaOffset = [-1 -1].*( ([Mh,Mv]-1 ) .* antennaSpacing ) / 2;
    

    %% Computing antenna coordinates
    antennaPositions = zeros(3,M);
    for m = 1 : M % Loop over antennas
        antennaPositions(1,m) = 0; % All antennas are located in the YZ-plane
        antennaPositions(2,m) = antennaOffset(1) + ...
            antennaSpacing(1) * floor( (m-1) / Mv);
        antennaPositions(3,m) = antennaOffset(2) + ...
            antennaSpacing(2) * mod(m-1, Mv);
    end
end
end

function [G, alpha] = fucntion_compute_proposed_grid_fixed_size_fixed_xi(Q,tol,xi,lambda,delta_H,M_H,delta_V,M_V,b,R_min,R_max,varargin)

%% Auxiliary parameters
L_V = (M_V-1)*delta_V; % Vertical array aperture

%% Check: is a specific coverage region given?
if nargin >= 15
    rho_min = varargin{1};
    rho_max = varargin{2};
    phi_min = varargin{3};
    phi_max = varargin{4};
end

%% Check: is (47) satisfied?
if xi > 1/10 * lambda/L_V^2
    warning('The condition on xi is not satisfied')
end

%% Computing the RP-circles according to (51)
% Initialization (n = 0)
R0 = R_min; % for RP-circles
R_vec = R0;
if (R0 >= R_max) || (xi*R0 >= 1)
    exit_condition = true;
else
    exit_condition = false;
end
% Recursion (n = 1,2, ...)
if (xi > 0)
    while(~exit_condition)
        R_n = R_vec(end) / (1-xi*R_vec(end));
        R_vec = [R_vec,R_n];
        if (R_n >= R_max) || (xi*R_n >= 1)
            exit_condition = true;
        else
            exit_condition = false;
        end
    end
end

%% Computing the value of alpha such that the grid size approximately equals Q (within the tolerance)
alpha_min = 0; alpha_max = 1;
exit_condition = false;
N_bisections = 20; % Maximum number of bisections
i = 0;
while (~exit_condition && i <= N_bisections) % Loop on alpha
    i = i + 1; % Update the iteration counter
    alpha = (alpha_min + alpha_max)/2; % Update the value of alpha
        K_max = floor(M_H*delta_H/alpha/lambda); % Computing K_max
            
    %% Building the grid
    G = [];
    for k = -K_max : K_max % Loop on level curve
        Gamma = k*alpha*lambda/(M_H*delta_H);
        for n = 1 : length(R_vec)
            R_n = R_vec(n);
            % The following line checks if an interception between the current level
            % curve and RP-circle exists
            if(R_n^2*(1-Gamma^2)-b^2 >= 0)
                G = [G,[sqrt(R_n^2*(1-Gamma^2)-b^2);R_n*Gamma;-b]];
            end
        end
    end
    
    %% (Optional) Keeping only the points within the angular sector of interest
    if nargin >= 15
        for g = 1 : size(G,2)
            rho_g = sqrt(G(1,g)^2 + G(2,g)^2);
            phi = atan(G(2,g) / G(1,g));
            if phi > phi_max || phi < phi_min || rho_g > rho_max || rho_g < rho_min
                G(:,g) = NaN;
            end
        end
        G = rmmissing(G,2);
    end

    %% Check: is grid size Q (within tolerence) for the current value of alpha?
    Q_real = size(G,2);
    if (Q_real >= Q*(1-tol) && Q_real <= Q*(1+tol))
        exit_condition = true;
    elseif Q_real <= Q*(1-tol)
        alpha_max = alpha;
    else
        alpha_min = alpha;
    end
end

% if (~exit_condition)
%     G = [];
%     alpha = [];
% end
end

function H = function_compute_LoS_channel(lambda,antennaPositions,ues_positions)
%
% H = function_compute_LoS_channel(lambda,antennaPositions,ues_positions)

%% Auxiliary Parameters
K = size(ues_positions,2); % Total Number of UEs
M = size(antennaPositions,2); % Total number of antennas

%% Initializations
H = zeros(M,K);
for k = 1 : K % Loop on UEs
   
    d = vecnorm(ues_positions(:,k));
        d_l = vecnorm(antennaPositions - ues_positions(:,k)).'; % spherical distance
            g_l_los = (lambda./(4*pi*d_l)); % FSPL of LOS component

    % Spherical model
    b_l = exp(1j*2*pi/lambda*(d_l-d)); % steering vector /w. spherical distance
        H(:,k) = g_l_los .* b_l; % LOS component

end
end

function NMSE_opt = function_compute_nmse_opt(W,H)

Q = size(W,2); % Dictionary size
numberofSetups = size(H,2);

NMSE_opt_vec = ones(numberofSetups,1);
for pp = 1 : numberofSetups % Loop on setups (UE's position / channel)
    
    %% Computing the channel
    h = H(:,pp);

    for ww = 1 : Q % Loop on dictionary's columns
        if (ww == 1)
            NMSE_opt_vec(pp) = 1 - abs(W(:,ww)'*h)^2 / vecnorm(W(:,ww))^2 / vecnorm(h)^2;
        else
            NMSE_opt_vec(pp) = min(NMSE_opt_vec(pp),1 - abs(W(:,ww)'*h)^2 / vecnorm(W(:,ww))^2 /vecnorm(h)^2);
        end
    end
end

NMSE_opt = mean(NMSE_opt_vec);
end
