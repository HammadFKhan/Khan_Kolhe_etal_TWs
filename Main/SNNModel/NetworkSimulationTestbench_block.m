clear
%% Network Paramters 
%Number of neurons in one dimension 
grid_size = 100;
excitatory_ratio = 0.8;
% Size of the patch of cortex to simulate 
grid_length = 0.6e-3; % in m

%% Connectivity Parameters
sigma = 0.4e-3; %% in m 
% Speed of AP 
vAP = 0.2; % in m/s
% Synaptic delay 
tau_syn = 400e-6; % in seconds
%kden = 0.009;
kden = 0.0073;
% kden = 0.016;
%% Synapse parameters
%GE = 3e-9;
%GI = 30e-9;
GE = 1.25e-9;
GI = 12.5e-9;

%% Simulation Parameters
% time step of simulation in s
time_step = 0.1e-3;
% Total time of simulation in s 
total_time = 0.705;

%% Saving session
saveFlag = 0;
if saveFlag == 1
    savepath =  '/home/min/a/okolhe/SNNNetworkSimulation';%uigetdir(path);
    %foldername = 'SNN_block_250x250_1200ms_NoStim_highConnections_lowG1e9';
    foldername = 'SNN_block_250x250_700ms_stim_axonconnections_more_spread_lessconnections';
    sessionName = [savepath,'/',foldername,'/','SNN.mat'];
    folderpath = [savepath, '/' , foldername];
    mkdir(folderpath);
    % filename = [savepath,'/','SNN2LayerStimulation300x300startup_20hz_200ms.avi'];
end

%% Calculating some network parameters for generating external spikes
target_neuron_density = 2.8125e10; % per m2
% Number of E and I neurons
num_neurons = grid_size^2;
N_E = (ceil(sqrt(excitatory_ratio* num_neurons)))^2;
N_I = (ceil(sqrt((1-excitatory_ratio)* num_neurons)))^2;
grid_size_e = sqrt(N_E);
grid_size_i = sqrt(N_I);
num_neurons =  N_E+N_I;
spacing_e =  grid_length/ grid_size_e;
spacing_i = grid_length/ grid_size_i; 

%% Generating external input to the network
disp('Generating external spike train....');
N = num_neurons;             % Number of neurons
rate_startup = 20;              % baseline firing rate
rate_stimulation = 200;           % stimulation modulated firing rate
rate_baseline = 0; 

startup_duration = 0.2; 
baseline_prestim = 0.1;
stim_duration = 0.025;
dt = time_step; 

stim_patch_diameter = 0.75e-3;
stim_patch_diameter_neurons = round((stim_patch_diameter/grid_length)*grid_size_e);
stim_mask = create_circular_patch(grid_size_e,stim_patch_diameter_neurons);
stim_mask = reshape(stim_mask,[],1);

% stim_mask = [stim_mask;zeros(N_I,1)];
stim_spikes = logical(generate_poisson_spikes_N(N_E, rate_stimulation, stim_duration, dt).*stim_mask);

%% Making axon connections 
disp('Adjusting spike train according axon projections');
% Assigning x-y coordinates to the neurons
x_origin = (grid_size_e*spacing_e)/2;
y_origin = (grid_size_e*spacing_e)/2;

[X_e,Y_e] = meshgrid( (1: grid_size_e), (1: grid_size_e));
X_e = (reshape(X_e,[],1)*spacing_e)-x_origin;
Y_e = (reshape(Y_e,[],1)*spacing_e)-y_origin;

neuron_positions = [X_e, Y_e];  % Nx2 matrix
sigma_axon = 100e-6; 
n_axon_connections  = 5;
C = generate_connection_matrix(neuron_positions, sigma_axon, n_axon_connections);  % Convert to meters if needed
stim_spikes_adjusted = (stim_spikes'*C)';

stim_spikes_adjusted = [stim_spikes_adjusted;zeros(N_I,size(stim_spikes_adjusted,2))];

spike_train_ext = [generate_poisson_spikes_N(N, rate_startup, startup_duration, dt) generate_poisson_spikes_N(N, rate_baseline, baseline_prestim, dt) stim_spikes_adjusted];% generate_poisson_spikes_N(N, rate_baseline, total_time-startup_duration-baseline_prestim-stim_duration, dt)];

disp('Done!');

%% Simulation
time_to_save = 0.1;
disp('Starting simulation...');
[SNN] =  NetworkSimulation2Layer_CPP_block_mex(grid_size,excitatory_ratio,grid_length,sigma,vAP,tau_syn,kden,GE,GI,time_step,total_time,spike_train_ext,folderpath,time_to_save);

%% Saving workspace
save(sessionName,"-v7.3");


% Reading binfiles 
folderpath = [savepath, '/' , foldername];
spikes_binfile = [folderpath,'/','spikes'];
v_neurons_binfile = [folderpath,'/','v_neurons'];
gi_neurons_binfile = [folderpath,'/','gi_neurons'];
ge_neurons_binfile = [folderpath,'/','ge_neurons'];
snn_matfile = [folderpath,'/','SNN.mat'];

spikes = read_logical_matrix_bin(spikes_binfile);
v_neurons = read_matrix_bin(v_neurons_binfile);
ge_neurons = read_matrix_bin(ge_neurons_binfile);
gi_neurons = read_matrix_bin(gi_neurons_binfile);

%%
figure();
plot(v_neurons(6,:)); hold on;
yyaxis right
plot(ge_neurons(6,:));
plot(gi_neurons(6,:));

%% Plotting
fig(4) = plotSpikingNetwork(SNN,spikes,ge_neurons,gi_neurons);
