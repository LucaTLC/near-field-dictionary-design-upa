% This script is intended to test and validate the functionality of
% function_compute_proposed_grid_fixed_size.m.

F = findall(0,'type','figure','tag','TMWWaitbar');
delete(F);
clear
close all
clc

addpath('..')

%% Constants
SpeedOfLight = 3e8; % Speed of light [m/sec]

%% System parameters
f = 30e9; % Carrier Frequency [Hz]
    lambda = SpeedOfLight/f; % Wavelength [m]

%% Array parameters (ULA or UPA)
Mh = 101; % Number of antennas along the y-axis (horizontal)
Mv = 11; % Number of antennas along the z-axis (vertical)
    M = Mh*Mv; % Total number of antennas
dh = 0.5*lambda; % Horizontal spacing
    Lh = dh*(Mh-1); % Horizontal array size [m]
dv = 0.5*lambda; % Vertical spacing
    Lv = dv*(Mv-1); % Vertical array size [m]
        L = sqrt(Lh^2 + Lv^2); % Array size [m]
b = 5; % Height offset between the reference plane and the base station [m]

%% Coverage area parameters
rho_min = 5; % Minimum radial distance [m]
rho_max = 100; % Maximum radial distance [m]
phi_min = -pi/3; % Minimum azimuth angle [rad]
phi_max = pi/3; % Maximum azimuth angle [rad]

%% Dictionary parameters
Q = M; % Dictionary size
tol = 0.1; % Tolerance on dictionary size
xi_max = 1/10 * lambda/Lv^2; % Maximum value of xi. It must satisfy (47)
xi_min = xi_max / 1e1; % Minimum value of xi
numberOfXi = 10; % Number of candidate values of xi
numberOfNMSEOptSetups = 100; % number of UE's locations for NMSE_opt computation
R_min = sqrt(rho_min^2 + b^2);
R_max = sqrt(rho_max^2 + b^2);

%%%%%%%%%%%%%%%%%%%%%%%%%%%% END OF PARAMETERS %%%%%%%%%%%%%%%%%%%%%%%%%%%%

%% Computing antenna positions
antennaPositions = function_compute_antenna_positions(Mh,Mv,dh,dv,lambda); % antenna positions

%% Computing H_nmse_opt for NMSE_opt minimization
rho_nmse_opt_vec = sqrt(rand(1,numberOfNMSEOptSetups) * (rho_max^2 - rho_min^2) + rho_min^2); % Distance on XY plane
phi_nmse_opt_vec = phi_min + rand(1,numberOfNMSEOptSetups)*(phi_max-phi_min); % Azimuth
z_nmse_opt_vec = -b*ones(1,numberOfNMSEOptSetups);
    ue_positions_nmse_opt = [rho_nmse_opt_vec.*cos(phi_nmse_opt_vec);...
                                 rho_nmse_opt_vec.*sin(phi_nmse_opt_vec);...
                                 z_nmse_opt_vec];
        H_nmse_opt_vec = function_compute_LoS_channel(lambda,antennaPositions,ue_positions_nmse_opt);

%% Computing the proposed grid
[G_proposed, xi_proposed, alpha_proposed, nmse_opt_proposed] = function_compute_proposed_grid_fixed_size(Q,tol,lambda,dh,Mh,dv,Mv,b,H_nmse_opt_vec,xi_min,xi_max,numberOfXi,R_min,R_max,rho_min,rho_max,phi_min,phi_max);
    Q_proposed = size(G_proposed,2);



%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% PLOTTING %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

fig_grid = figure();
box on 
if (~isempty(G_proposed))
    % scatter(G(1,:),G(2,:),10,'ko')
    scatter3(G_proposed(1,:),G_proposed(2,:),G_proposed(3,:),20,'ko','filled')
    grid on
    xlabel('$x [m]$','Interpreter','latex')
    xlim([0,rho_max])
    ylabel('$y [m]$','Interpreter','latex')
    ylim([-rho_max,rho_max])
    zlabel('$z [m]$','Interpreter','latex')
    set(gca,'FontSize',14)

    % fig_grid.Position = [100 300 500 350];
    theme(fig_grid,'light');
end
function_visualize_coverage_area(rho_min,rho_max,phi_min,phi_max,b)
view(3)

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% FUNCTIONS %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function antennaPositions = function_compute_antenna_positions(Mh,Mv,dh,dv,lambda)
%
% antennaPositions = function_compute_antenna_positions(Mh,Mv,dh,dv,A,lambda)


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

function function_visualize_coverage_area(rho_min,rho_max,phi_min,phi_max,b)
%
% function_visualize_coverage_area(rho_min,rho_max,phi_min,phi_max,b)

hold on
N_points = 200;

rho_vec = linspace(rho_min,rho_max,N_points).';
phi_vec = linspace(phi_min,phi_max,N_points).';

short_arc = [rho_min*cos(phi_vec),rho_min*sin(phi_vec),-b*ones(N_points,1)];
long_arc = [rho_max*cos(phi_vec),rho_max*sin(phi_vec),-b*ones(N_points,1)];
high_segment = [rho_vec * cos(phi_max),rho_vec * sin(phi_max),-b*ones(N_points,1)];
low_segment = [rho_vec * cos(phi_min),rho_vec * sin(phi_min),-b*ones(N_points,1)];

% Plotting (with plot3)
plot3(short_arc(:,1),short_arc(:,2),short_arc(:,3),'b:','LineWidth',2)
plot3(long_arc(:,1),long_arc(:,2),long_arc(:,3),'b:','LineWidth',2)
plot3(high_segment(:,1),high_segment(:,2),high_segment(:,3),'b:','LineWidth',2)
plot3(low_segment(:,1),low_segment(:,2),low_segment(:,3),'b:','LineWidth',2)

% Plotting (with scatter3)
% S = [short_arc;high_line;long_arc;low_line];
% S(:,3) = -b*ones(size(S,1),1);
% scatter3(S(:,1),S(:,2),S(:,3),10,'bo');
end