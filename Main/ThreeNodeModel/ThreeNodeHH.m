%% Replicate/modify Vicente et al. 2008 Fig. 1
% Dynamical relaying with optional direct N1 <-> N3 connections
% Connection-specific excitatory synaptic strengths

clear; clc; 

%% Parameters
dt = 0.02;          % ms
t_pre = 200;        % ms before coupling
t_post = 1000;      % ms after coupling
t = -t_pre:dt:t_post;
Nt = length(t);
N = 3;

%% HH parameters
C  = 1.0;
gNa = 120;
gK  = 36;
gL  = 0.3;
ENa = 50;
EK  = -77;
EL  = -54.5;
Iext = 10;

%% Synapse parameters
Esyn = 0;           % excitatory reversal potential, mV
tau_r = 0.1;        % ms
tau_d = 3.0;        % ms
delay = 6.0;        % ms

%% Connection-specific synaptic strengths
% Gsyn(post,pre) = synaptic strength from pre -> post, mS/cm^2

Gsyn = zeros(N);

% Relay motif: N1 <-> N2 <-> N3
Gsyn(2,1) = 0.10;   % N1 -> N2
Gsyn(1,2) = 0.10;   % N2 -> N1
Gsyn(3,2) = 0.10;   % N2 -> N3
Gsyn(2,3) = 0.10;   % N3 -> N2

% Gsyn(2,1) = 0.0;   % N1 -> N2
% Gsyn(1,2) = 0.0;   % N2 -> N1
% Gsyn(3,2) = 0.0;   % N2 -> N3
% Gsyn(2,3) = 0.0;   % N3 -> N2

% Direct outer reciprocal connections: N1 <-> N3
Gsyn(1,3) = 0.05;   % N3 -> N1
Gsyn(3,1) = 0.05;   % N1 -> N3

W = Gsyn > 0;

%% Initial conditions
phaseOffsets = [0, 4, 9];  % ms

[V0, m0, h0, n0] = get_HH_phase_initial_conditions(phaseOffsets, ...
    dt, Iext, C, gNa, gK, gL, ENa, EK, EL);

V = zeros(N,Nt);
m = zeros(N,Nt);
h = zeros(N,Nt);
n = zeros(N,Nt);

V(:,1) = V0(:);
m(:,1) = m0(:);
h(:,1) = h0(:);
n(:,1) = n0(:);

spikeTimes = cell(N,1);

%% Simulation loop
for k = 1:Nt-1

    coupling_on = t(k) >= 0;
    Isyn = zeros(N,1);

    if coupling_on
        for post = 1:N
            for pre = 1:N
                if W(post,pre)
                    s = syn_alpha_sum(t(k), spikeTimes{pre}, delay, tau_r, tau_d);
                    Isyn(post) = Isyn(post) - Gsyn(post,pre)*s*(V(post,k) - Esyn);
                end
            end
        end
    end

    for i = 1:N
        [dV,dm,dh,dn] = HH_deriv(V(i,k), m(i,k), h(i,k), n(i,k), ...
            Iext + Isyn(i), C, gNa, gK, gL, ENa, EK, EL);

        V(i,k+1) = V(i,k) + dt*dV;
        m(i,k+1) = m(i,k) + dt*dm;
        h(i,k+1) = h(i,k) + dt*dh;
        n(i,k+1) = n(i,k) + dt*dn;
    end

    for i = 1:N
        if V(i,k) < 0 && V(i,k+1) >= 0
            spikeTimes{i}(end+1) = t(k); %#ok<SAGROW>
        end
    end
end

%% Plot membrane voltages
figure('Color','w','Position',[200 200 750 520]);

plotWindow = t >= -50 & t <= 950;
labels = {'Neuron 1 outer','Neuron 2 relay','Neuron 3 outer'};

axV = gobjects(N,1);

for i = 1:N
    axV(i) = subplot(3,1,i);
    plot(t(plotWindow), V(i,plotWindow), 'k', 'LineWidth', 1.2);
    hold on;
    xline(0,'--','Coupling on');
    ylabel('mV');
    title(labels{i});
    ylim([-100 60]);
    box off;

    if i < N
        set(gca,'XTickLabel',[]);
    else
        xlabel('Time from coupling onset (ms)');
    end
end

linkaxes(axV,'x');
sgtitle('Three-neuron delayed network');

%% Raster plot
figure('Color','w','Position',[250 250 750 260]);
hold on;

for i = 1:N
    st = spikeTimes{i};
    st = st(st >= -50 & st <= 950);
    scatter(st, i*ones(size(st)), 28, 'k', 'filled');
end

xline(0,'--','Coupling on');
ylim([0.5 3.5]);
yticks(1:3);
yticklabels({'N1 outer','N2 relay','N3 outer'});
xlabel('Time from coupling onset (ms)');
title('Spike raster');
box off;

%% Outer-neuron lag analysis
s1 = spikeTimes{1};
s3 = spikeTimes{3};

s1 = s1(s1 > 50);
s3 = s3(s3 > 50);

lags = nan(size(s1));

for k = 1:length(s1)
    [~,idx] = min(abs(s3 - s1(k)));
    lags(k) = s3(idx) - s1(k);
end

figure('Color','w','Position',[300 300 650 300]);
plot(s1, lags, 'ko-', 'LineWidth', 1.5, 'MarkerFaceColor','k');
hold on;
yline(0,'--');
xlabel('Spike time of neuron 1 after coupling onset (ms)');
ylabel('Nearest spike lag: N3 - N1 (ms)');
title('Outer-neuron spike lag');
box off;

%% Late voltage plot
figure('Color','w','Position',[350 350 750 420]);

lateWindow = t >= 150 & t <= 950;
axLate = gobjects(N,1);

for i = 1:N
    axLate(i) = subplot(3,1,i);
    plot(t(lateWindow), V(i,lateWindow), 'k', 'LineWidth', 1.2);
    ylabel('mV');
    title(labels{i});
    ylim([-100 60]);
    box off;

    if i < N
        set(gca,'XTickLabel',[]);
    else
        xlabel('Time from coupling onset (ms)');
    end
end

linkaxes(axLate,'x');
sgtitle('Late period');

%% Estimate firing rate
sigma_ms = 20;
kernel_half_width = 5*sigma_ms;

tkernel = -kernel_half_width:dt:kernel_half_width;
gauss_kernel = exp(-tkernel.^2/(2*sigma_ms^2));
gauss_kernel = gauss_kernel / sum(gauss_kernel);

spikeTrain = zeros(N,Nt);

for i = 1:N
    st = spikeTimes{i};
    for s = 1:length(st)
        [~,idx] = min(abs(t - st(s)));
        spikeTrain(i,idx) = 1;
    end
end

firingRate = zeros(N,Nt);

for i = 1:N
    firingRate(i,:) = conv(spikeTrain(i,:), gauss_kernel, 'same') * (1000/dt);
end

%% Plot firing rate
figure('Color','w','Position',[300 300 750 350]);
hold on;

plot(t, firingRate(1,:), 'LineWidth', 1.5);
plot(t, firingRate(2,:), 'LineWidth', 1.5);
plot(t, firingRate(3,:), 'LineWidth', 1.5);

xline(0,'--','Coupling on');

xlabel('Time from coupling onset (ms)');
ylabel('Firing rate (Hz)');
title('Instantaneous firing rate');
legend({'Neuron 1 outer','Neuron 2 relay','Neuron 3 outer'}, 'Location','best');
box off;
xlim([-100 400]);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Helper functions
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function [dV,dm,dh,dn] = HH_deriv(V,m,h,n,I,C,gNa,gK,gL,ENa,EK,EL)

    [am,bm,ah,bh,an,bn] = HH_rates(V);

    INa = gNa*m^3*h*(V - ENa);
    IK  = gK*n^4*(V - EK);
    IL  = gL*(V - EL);

    dV = (-INa - IK - IL + I)/C;
    dm = am*(1-m) - bm*m;
    dh = ah*(1-h) - bh*h;
    dn = an*(1-n) - bn*n;
end

function [am,bm,ah,bh,an,bn] = HH_rates(V)

    if abs(V + 40) < 1e-7
        am = 1.0;
    else
        am = 0.1*(V+40)/(1 - exp(-(V+40)/10));
    end

    bm = 4*exp(-(V+65)/18);

    ah = 0.07*exp(-(V+65)/20);
    bh = 1/(1 + exp(-(V+35)/10));

    if abs(V + 55) < 1e-7
        an = 0.1;
    else
        an = 0.01*(V+55)/(1 - exp(-(V+55)/10));
    end

    bn = 0.125*exp(-(V+65)/80);
end

function s = syn_alpha_sum(tnow, spikeTimes, delay, tau_r, tau_d)

    s = 0;

    if isempty(spikeTimes)
        return;
    end

    spikeTimes = spikeTimes(spikeTimes >= 0);

    for k = 1:length(spikeTimes)
        x = tnow - spikeTimes(k) - delay;

        if x > 0
            alpha = (exp(-x/tau_d) - exp(-x/tau_r)) / (tau_d - tau_r);
            s = s + alpha;
        end
    end
end

function [V0,m0,h0,n0] = get_HH_phase_initial_conditions(phaseOffsets, ...
    dt, Iext, C, gNa, gK, gL, ENa, EK, EL)

    Tsim = 1000;
    ttmp = 0:dt:Tsim;
    Nt = length(ttmp);

    V = zeros(1,Nt);
    m = zeros(1,Nt);
    h = zeros(1,Nt);
    n = zeros(1,Nt);

    V(1) = -65;

    [am,bm,ah,bh,an,bn] = HH_rates(V(1));
    m(1) = am/(am+bm);
    h(1) = ah/(ah+bh);
    n(1) = an/(an+bn);

    spikeIdx = [];

    for k = 1:Nt-1
        [dV,dm,dh,dn] = HH_deriv(V(k), m(k), h(k), n(k), ...
            Iext, C, gNa, gK, gL, ENa, EK, EL);

        V(k+1) = V(k) + dt*dV;
        m(k+1) = m(k) + dt*dm;
        h(k+1) = h(k) + dt*dh;
        n(k+1) = n(k) + dt*dn;

        if V(k) < 0 && V(k+1) >= 0
            spikeIdx(end+1) = k; %#ok<AGROW>
        end
    end

    refIdx = spikeIdx(end-3);
    Ncells = length(phaseOffsets);

    V0 = zeros(Ncells,1);
    m0 = zeros(Ncells,1);
    h0 = zeros(Ncells,1);
    n0 = zeros(Ncells,1);

    for i = 1:Ncells
        idx = refIdx + round(phaseOffsets(i)/dt);

        V0(i) = V(idx);
        m0(i) = m(idx);
        h0(i) = h(idx);
        n0(i) = n(idx);
    end
end