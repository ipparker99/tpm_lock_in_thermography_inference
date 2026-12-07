% Configuration script to choose values for model inputs Isaac Parker
% 12/7/2026 Configuration file for lsqnonlin fit variables. Edit the
% variables on to set initial guesses for learned parameters and values for
% fixed parameters held constant during optimization.

% Clear workspace
clear

% Sample properties and experimental parameters
% Graphite coating properties

% Initial guesses for free (learned) parameters
Kc = 24;         % thermal conductivity (W/m/K)
tc = 2e-6;       % thickness (m)

% Value for fixed parameters values that are not optimized
Dc = 15.1E-06;   % thermal diffusivity (m^2/s)
Cc = Kc/Dc;      % volumetric heat capacity (J/m^3/K)
ac = 3.4385E+07; % optical absorption coefficient (1/m)
Rc = 0.32;       % optical reflectivity, R in [0,1]


% Nickel substrate properties
% Initial guess for free (learned) parameters
Ksub = 60.7;       % thermal conductivity (W/m/K)
tsub = 1.5e-3;     % thickness (m)


% Values for fixed parameters that are not optimized
Dsub = 14.9E-06;   % thermal diffusivity (m^2/s)
Csub = Ksub/Dsub;      % volumetric heat capacity (J/m^3/K)
asub = 8.2547E+07; % optical absorption coefficient (1/m)
Rsub = 0.63;       % optical reflectivity


% Heat source properties
% Free (learned) parameters
ry = 100E-06; % laser radius in y direction (m)
rx = 122E-06; % laser radius in x-direction (m)

% Fixed properties held constant during optimization
P = 150e-3; % laser power (W)
f = 19; % modulation frequency (Hz)


% Thermal contact resistance
Rth = 0;


% Consolidate properties into arrays and save variables
% Thermal conductivity tensors (isotropic configuration)
K = [Kc,Ksub;
      0, 0;
      0, 0;
     Kc,Ksub;
      0, 0;
     Kc,Ksub];


% Film-substrate property arrays
C = [Cc,Csub];
a = [ac,asub];
R = [Rc,Rsub];
h = [tc,tsub];


% Laser radius in x and y direction
r = [rx, ry];

% Phase offset initial guess (deg) 
offset = -50;

% Free parameters that are learned during the optimization
free.K = K;
free.tc = tc;
free.r = r;
free.offset = offset;

x0 = [free.K(1,1), free.K(1,2), free.tc, free.r(1), free.r(2),...
    free.offset];
q0 = to_log(x0);

% Fixed parameters that are not optimized
fixed.C = C;
fixed.tsub = h(2);
fixed.a = a;
fixed.R = R;
fixed.P = P;
fixed.f = f;
fixed.Rth = Rth;

% Load data
data = load("data.mat");

% Save config.mat
save(fullfile("setup","config.mat"), "free", "fixed", "data", "q0");

% Add project root and subfolders to MATLAB path
addpath(genpath(pwd))

% Clear workspace
clear