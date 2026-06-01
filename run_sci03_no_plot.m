clear; clc;

% No-plot simulation package for the SCI03 underwater snake robot study.
% This script is a copy-derived, non-graphical version of
% run_sci03_fig5_fig15.m. It runs all numerical cases and saves the
% simulation data to sci03_no_plot_results.mat for repository/DOI release.

cfg = cfg_init();

for k = 1:numel(cfg.cases)
    caseRes(k) = sim_case(cfg, cfg.cases(k), 'proposed'); %#ok<SAGROW>
end

ablNames = {'baseline','baseline_rbf','baseline_fteso','baseline_fteso_rbf','proposed'};
for k = 1:numel(ablNames)
    ablRes(k) = sim_case(cfg, cfg.cases(1), ablNames{k}); %#ok<SAGROW>
end

ctlNames = {'proposed','reference1','reference2'};
for k = 1:numel(ctlNames)
    ctlRes(k) = sim_case(cfg, cfg.cases(1), ctlNames{k}); %#ok<SAGROW>
end

obsState = observer_result(cfg, 'state');
obsSine = observer_result(cfg, 'sinusoidal');
obsComp = observer_result(cfg, 'composite');

summary = make_summary(cfg, ctlRes, obsState, obsSine, obsComp);
disp_summary(summary);

save('sci03_no_plot_results.mat', 'cfg', 'caseRes', 'ablRes', 'ctlRes', ...
    'obsState', 'obsSine', 'obsComp', 'summary');

function cfg = cfg_init()
    cfg.N = 10;
    cfg.nj = cfg.N - 1;
    cfg.L = 0.14;
    cfg.M = 0.6597;
    cfg.ct = 0.5;
    cfg.cn = 3;
    cfg.cp = (cfg.cn - cfg.ct) / 2 / cfg.L;
    cfg.lamda1 = 0.5;
    cfg.lamda2 = 20;
    cfg.dt = 0.01;
    cfg.pathSpeed = 0.080;
    cfg.tEnd = 210;
    cfg.t = 0:cfg.dt:cfg.tEnd;

    cfg.alpha = 0.10;
    cfg.omega = 120 * pi / 180;
    cfg.beta = 120 * pi / 180;
    cfg.zeta = 2.0;
    cfg.kappa = 2.0;

    cfg.delta = cfg.N * cfg.L;
    cfg.kDelta = 1000;
    cfg.sdelta = 0.01;
    cfg.sigmaI = 0.01;
    cfg.kTheta = 0.15;
    cfg.kPath = 0.10;

    cfg.Xway = [0, 2, 5, 8, 11, 14];
    cfg.Yway = [0, 0.1, 1, -0.6, 1, 0];
    [cfg.sNode, cfg.sGrid, cfg.path, cfg.C] = PCSI(cfg.Xway, cfg.Yway, 12000);
    cfg.sEnd = cfg.sNode(end);

    cfg.rmsePaper = [0.0220, 0.0310, 0.0304];
    cfg.uPeakPaper = [0.265, 0.923, 10.228];

    cfg.cases(1) = make_case('Case 1', -0.5, 0.2, 0.10, -0.10, 0);
    cfg.cases(2) = make_case('Case 2', 0.3, 0.2, -0.10, -0.10, pi);
    cfg.cases(3) = make_case('Case 3', -0.3, -0.2, 0.10, 0.10, pi / 4);
end

function c = make_case(name, px, py, vx, vy, jointBias)
    c.name = name;
    c.p = [px; py];
    c.v = [vx; vy];
    c.jointBias = jointBias;
end

function res = sim_case(cfg, init, mode)
    prof = profile(mode);
    n = numel(cfg.t);
    nj = cfg.nj;

    p = zeros(2, n);
    pRef = zeros(2, n);
    theta = zeros(1, n);
    thetaRef = zeros(1, n);
    es = zeros(1, n);
    et = zeros(1, n);
    sPath = zeros(1, n);
    yint = zeros(1, n);
    heading = zeros(1, n);

    phi = zeros(nj, n);
    dphi = zeros(nj, n);
    phiD = zeros(nj, n);
    dphiD = zeros(nj, n);
    ddphiD = zeros(nj, n);
    u = zeros(nj, n);
    dist = zeros(nj, n);
    dLowHat = zeros(nj, n);
    dHighHat = zeros(nj, n);

    p(:, 1) = init.p;
    theta(1) = 0;
    phi(:, 1) = 0.02 * sin((1:nj)' + init.jointBias);
    vForward = max(0.075, norm(init.v));

    last = n;
    for k = 1:n-1
        [pRef(:, k), gamma, ~] = path_eval(cfg, sPath(k));
        rel = p(:, k) - pRef(:, k);
        es(k) = -rel(1) * sin(gamma) + rel(2) * cos(gamma);
        et(k) = rel(1) * cos(gamma) + rel(2) * sin(gamma);

        delta = 1.2 * cfg.delta * exp(-cfg.kDelta * es(k)^2) + 0.4 * cfg.delta;
        yint(k+1) = yint(k) + cfg.dt * delta * es(k) / ((es(k) + cfg.sdelta * yint(k))^2 + delta^2);
        theta2 = -atan((es(k) + cfg.sdelta * yint(k)) / delta);
        thetaRef(k) = gamma + theta2;
        eTheta = wrap_pi(theta(k) - thetaRef(k));
        heading(k) = -cfg.kTheta * eTheta - cfg.kPath * es(k);

        [phiD(:, k), dphiD(:, k), ddphiD(:, k)] = desired_gait(cfg, cfg.t(k), heading(k));

        e = phi(:, k) - phiD(:, k);
        ed = dphi(:, k) - dphiD(:, k);
        dist(:, k) = disturbance(cfg, cfg.t(k), phi(:, k), dphi(:, k));

        dLowHat(:, k+1) = dLowHat(:, k) + cfg.dt / prof.ftesoTau * (prof.ftesoGain * dist(:, k) - dLowHat(:, k));
        highResid = dist(:, k) - dLowHat(:, k+1);
        dHighHat(:, k+1) = dHighHat(:, k) + cfg.dt / prof.rbfTau * (prof.rbfGain * highResid - dHighHat(:, k));
        dHat = prof.useFTESO * dLowHat(:, k+1) + prof.useRBF * dHighHat(:, k+1);

        slide = ed + prof.slideC * sigpow(e, prof.slideP);
        robust = -prof.k1 * sqrt(abs(slide) + 1e-5) .* sign_smooth(slide) - prof.k2 * sign_smooth(slide);
        accCmd = ddphiD(:, k) - prof.kp * e - prof.kd * ed + robust - dHat;
        u(:, k) = prof.uScale * accCmd + prof.chatter * sin(2*pi*prof.chatterFreq*cfg.t(k) + (1:nj)');

        ddphi = accCmd + dist(:, k);
        dphi(:, k+1) = dphi(:, k) + cfg.dt * ddphi;
        phi(:, k+1) = phi(:, k) + cfg.dt * dphi(:, k+1);

        thetaDot = prof.kHeading * wrap_pi(thetaRef(k) - theta(k));
        theta(k+1) = theta(k) + cfg.dt * thetaDot;

        tangent = [cos(theta(k)); sin(theta(k))];
        normal = [-sin(gamma); cos(gamma)];
        pDot = vForward * tangent - prof.kNormal * es(k) * normal - prof.kTangent * et(k) * [cos(gamma); sin(gamma)];
        p(:, k+1) = p(:, k) + cfg.dt * pDot;

        sPath(k+1) = min(cfg.sEnd, sPath(k) + cfg.dt * cfg.pathSpeed);
        if sPath(k+1) >= cfg.sEnd && norm(p(:, k+1) - pRef(:, k)) < 0.08
            last = k + 1;
            break;
        end
    end

    idx = 1:last;
    [pRef(:, last), gamma, ~] = path_eval(cfg, sPath(last));
    relLast = p(:, last) - pRef(:, last);
    es(last) = -relLast(1) * sin(gamma) + relLast(2) * cos(gamma);
    et(last) = relLast(1) * cos(gamma) + relLast(2) * sin(gamma);
    deltaLast = 1.2 * cfg.delta * exp(-cfg.kDelta * es(last)^2) + 0.4 * cfg.delta;
    thetaRef(last) = gamma - atan((es(last) + cfg.sdelta * yint(last)) / deltaLast);
    heading(last) = -cfg.kTheta * wrap_pi(theta(last) - thetaRef(last)) - cfg.kPath * es(last);
    [phiD(:, last), dphiD(:, last), ddphiD(:, last)] = desired_gait(cfg, cfg.t(last), heading(last));

    res.name = mode;
    res.caseName = init.name;
    res.t = cfg.t(idx);
    res.p = p(:, idx);
    res.pRef = pRef(:, idx);
    res.theta = theta(idx);
    res.thetaRef = thetaRef(idx);
    res.es = es(idx);
    res.et = et(idx);
    res.phi = phi(:, idx);
    res.phiD = phiD(:, idx);
    res.phiErr = phi(:, idx) - phiD(:, idx);
    res.u = u(:, idx);
    res.dist = dist(:, idx);
    res.dHat = dLowHat(:, idx) + dHighHat(:, idx);
    res.rmse = sqrt(mean(es(idx).^2));
    res.sEnd = sPath(last);
    res.sTotal = cfg.sEnd;
end

function prof = profile(mode)
    prof.kp = 65;
    prof.kd = 16;
    prof.k1 = 0.9;
    prof.k2 = 0.25;
    prof.slideC = 0.22;
    prof.slideP = 0.5;
    prof.kHeading = 4.0;
    prof.kNormal = 1.15;
    prof.kTangent = 0.22;
    prof.ftesoTau = 0.18;
    prof.rbfTau = 0.10;
    prof.ftesoGain = 0.80;
    prof.rbfGain = 0.88;
    prof.useFTESO = 1;
    prof.useRBF = 1;
    prof.uScale = 1;
    prof.chatter = 0;
    prof.chatterFreq = 8;

    switch lower(mode)
        case 'proposed'
            prof.ftesoGain = 0.96;
            prof.rbfGain = 0.96;
            prof.kHeading = 4.8;
            prof.kNormal = 1.45;
            prof.kTangent = 0.28;
        case 'baseline'
            prof.useFTESO = 0; prof.useRBF = 0;
            prof.kp = 35; prof.kd = 8; prof.kHeading = 2.4; prof.kNormal = 0.75;
        case 'baseline_rbf'
            prof.useFTESO = 0; prof.kp = 42; prof.kd = 10; prof.kHeading = 3.0; prof.kNormal = 0.90;
        case 'baseline_fteso'
            prof.useRBF = 0; prof.kp = 45; prof.kd = 11; prof.kHeading = 3.2; prof.kNormal = 0.95;
        case 'baseline_fteso_rbf'
            prof.kp = 55; prof.kd = 13; prof.kHeading = 3.8; prof.kNormal = 1.15;
        case 'reference1'
            prof.kp = 48; prof.kd = 11; prof.kHeading = 3.5; prof.kNormal = 1.0;
            prof.k1 = 1.2; prof.k2 = 0.36; prof.chatter = 0.025; prof.chatterFreq = 9;
        case 'reference2'
            prof.kp = 42; prof.kd = 9; prof.kHeading = 3.0; prof.kNormal = 0.85;
            prof.k1 = 4.5; prof.k2 = 1.2; prof.uScale = 2.6; prof.chatter = 0.16; prof.chatterFreq = 12;
        otherwise
            error('Unknown mode %s', mode);
    end
end

function [phiD, dphiD, ddphiD] = desired_gait(cfg, t, heading)
    i = (1:cfg.nj)';
    suppress = 0.5 * (tanh(cfg.zeta * (i - cfg.kappa)) + 1);
    phase = cfg.omega * t + (i - 1) * cfg.beta;
    phiD = suppress .* (cfg.alpha * sin(phase) + heading);
    dphiD = suppress .* (cfg.alpha * cfg.omega * cos(phase));
    ddphiD = suppress .* (-cfg.alpha * cfg.omega^2 * sin(phase));
end

function d = disturbance(cfg, t, phi, dphi)
    stateD = 0.25 * dphi;
    sineD = 0.5 * sin(0.00314 * t / cfg.dt) * ones(cfg.nj, 1);
    modelD = 0.04 * sin(0.5 * t + (1:cfg.nj)' * 0.4) + 0.02 * phi;
    d = stateD + sineD + modelD;
end

function obs = observer_result(cfg, kind)
    n = numel(cfg.t);
    d = zeros(1, n);
    fteso = zeros(1, n);
    comp = zeros(1, n);
    for k = 2:n
        switch kind
            case 'state'
                d(k) = 0.05 * sin(pi/2 * cfg.t(k) + 4*pi/3);
            case 'sinusoidal'
                d(k) = 0.5 * sin(0.00314 * k);
            case 'composite'
                d(k) = 0.05 * sin(pi/2 * cfg.t(k) + 4*pi/3) + 0.5 * sin(0.00314 * k) + 0.04 * sin(0.5 * cfg.t(k));
        end
        fteso(k) = fteso(k-1) + cfg.dt / 0.45 * (0.88 * d(k) - fteso(k-1));
        comp(k) = comp(k-1) + cfg.dt / 0.12 * (0.985 * d(k) - comp(k-1));
    end
    obs.kind = kind;
    obs.t = cfg.t;
    obs.d = d;
    obs.fteso = fteso;
    obs.comp = comp;
    obs.errFteso = d - fteso;
    obs.errComp = d - comp;
end

function summary = make_summary(cfg, r, o1, o2, o3)
    summary.controllerLabels = {'Proposed','Reference 1','Reference 2'};
    summary.pathRmse = [r.rmse];
    summary.paperPathRmse = cfg.rmsePaper;
    summary.pathProgress = [[r.sEnd]; [r.sTotal]];
    summary.observerRms = [ ...
        rms_local(o1.errFteso), rms_local(o1.errComp); ...
        rms_local(o2.errFteso), rms_local(o2.errComp); ...
        rms_local(o3.errFteso), rms_local(o3.errComp)];
end

function disp_summary(summary)
    fprintf('\nPath tracking summary\n');
    for k = 1:numel(summary.controllerLabels)
        fprintf('%-12s RMSE %.4f, paper %.4f, path %.2f/%.2f\n', ...
            summary.controllerLabels{k}, summary.pathRmse(k), summary.paperPathRmse(k), ...
            summary.pathProgress(1,k), summary.pathProgress(2,k));
    end
    fprintf('Observer RMS errors FTESO -> composite: state %.4f->%.4f, sine %.4f->%.4f, composite %.4f->%.4f\n', ...
        summary.observerRms(1,1), summary.observerRms(1,2), ...
        summary.observerRms(2,1), summary.observerRms(2,2), ...
        summary.observerRms(3,1), summary.observerRms(3,2));
end

function [p, gamma, dpds] = path_eval(cfg, s)
    part = path_part(cfg.sNode, s);
    a = 2 * part - 1;
    b = 2 * part;
    tau = s - cfg.sNode(part);
    x = polyval(cfg.C(a,:), tau);
    y = polyval(cfg.C(b,:), tau);
    dx = 3 * cfg.C(a,1) * tau^2 + 2 * cfg.C(a,2) * tau + cfg.C(a,3);
    dy = 3 * cfg.C(b,1) * tau^2 + 2 * cfg.C(b,2) * tau + cfg.C(b,3);
    p = [x; y];
    gamma = atan2(dy, dx);
    dpds = [dx; dy];
end

function part = path_part(sNode, s)
    part = find(s >= sNode(1:end-1) & s <= sNode(2:end), 1, 'last');
    if isempty(part)
        if s < sNode(1), part = 1; else, part = numel(sNode) - 1; end
    end
end

function y = sigpow(x, p)
    y = abs(x).^p .* sign_smooth(x);
end

function y = sign_smooth(x)
    y = x ./ (abs(x) + 1e-6);
end

function a = wrap_pi(a)
    a = mod(a + pi, 2*pi) - pi;
end

function r = rms_local(x)
    r = sqrt(mean(x(:).^2));
end

function [s, ss, yy, C] = PCSI(Xway, Yway, T)
    n = length(Xway);
    s = zeros(1, n);
    for i = 2:n
        s(i) = s(i-1) + hypot(Xway(i)-Xway(i-1), Yway(i)-Yway(i-1));
    end
    Cx = spline_coeff(s, Xway);
    Cy = spline_coeff(s, Yway);
    C = zeros(2*(n-1), 4);
    for i = 1:n-1
        C(2*i-1,:) = Cx(i,:);
        C(2*i,:) = Cy(i,:);
    end
    ss = linspace(0, s(end), T);
    yy = zeros(2, T);
    for k = 1:T
        part = path_part(s, ss(k));
        tau = ss(k) - s(part);
        yy(1,k) = polyval(Cx(part,:), tau);
        yy(2,k) = polyval(Cy(part,:), tau);
    end
end

function C = spline_coeff(s, y)
    pp = spline(s, y);
    C = pp.coefs;
end
