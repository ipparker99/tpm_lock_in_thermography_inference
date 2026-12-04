% Configuration script to choose values for model inputs
% Isaac Parker
% 8/24/2026 - v01
% Configuration file for lsqnonlin fit variables

clear

% Sample properties and experimental parameters ---------------------------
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
lzang = deg2rad(125); % laser angle with the x-axis
ry = 100E-06; % laser radius in y direction (m)
rx = 122E-06; % laser radius in x-direction due to lzang
P = 150e-3; % laser power (W)
f = 19; % modulation frequency (Hz)


% Thermal contact resistance
Rth = 0;
% End of sample properties and experimental parameters --------------------


% Consolidate properties into arrays and save variables -------------------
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


% Laser radius array
r = [rx, ry];

% Offset
offset = -50;

% Free parameters that are learned during the optimization
free.K = K;
free.tc = h(1);
free.r = r;
free.offset = offset;

% Fixed parameters that are held fixed during the optimization
fixed.C = C;
fixed.tsub = h(2);
fixed.a = a;
fixed.R = R;
fixed.P = P;
fixed.f = f;
fixed.Rth = Rth;

% Save, clear, and reload properties
save("config.mat","free","fixed")
% End of consolidate properties -------------------------------------------


% Load data
file = "data.mat";
data = load(fullfile("data",file));
% phaseinterp = scatteredInterpolant(data.X,data.Y,data.phase);
% maginterp = scatteredInterpolant(data.X,data.Y,data.amp);


save("config.mat", "data","-append");