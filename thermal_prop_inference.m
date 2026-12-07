clear
addpath(genpath(pwd))

config
clear

load(fullfile("setup","config.mat"), "free", "fixed", "data")

lsq_fit(fixed, data, q0)
