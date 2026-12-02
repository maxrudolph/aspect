% Reference solution for pistes_enceladus.prm: a thickening, initially
% stress free ice shell on a closed ocean, computed with PISTES
% (Planetary Ice Shell Thermal Evolution and Stress,
% https://github.com/maxrudolph/PISTES), Rudolph et al. (2022), Cooling
% crusts create concomitant cryovolcanic cracks, GRL 49, e2021GL094421.
%
% This is the Enceladus case of thickening_ice_shell.m in PISTES (Nimmo
% (2004) viscosity, no basal heating, no ammonia) with failure turned off:
% the shell never cracks, so the stresses and the ocean overpressure grow
% without bound. The loop below is the one of thickening_ice_shell.m
% without the failure and plotting code.
%
% Usage (MATLAB, from this directory):
%   pistes_dir = '/path/to/PISTES'; pistes_no_failure
% Writes pistes_reference_timeseries.txt and pistes_reference_profiles.txt
% (and pistes_reference.mat).

% Relative tolerance of the overpressure iteration in each time step.
% thickening_ice_shell.m uses 1e-2, with the overpressure of the previous
% time step as the first guess. Late in the run, the overpressure grows by
% less than 1% per time step, so the first guess is accepted and the
% increment is lost (the overpressure is updated incrementally), which
% underestimates the overpressure. Use a tight tolerance instead.
if ~exist('pex_tolerance','var')
    pex_tolerance = 1e-6;
end
if ~exist('output_suffix','var')
    output_suffix = '';
end
if ~exist('pistes_dir','var')
    pistes_dir = fullfile(getenv('HOME'),'Desktop','icymoons_thermal_stress');
end
addpath(fullfile(pistes_dir,'core'));

% Enceladus (thickening_ice_shell.m, isetup = 2)
Ro = 2.52e5;            % outer radius of ice shell (m)
h0 = 2.0e3;             % initial thickness (m)
Ri = Ro-h0;             % inner radius of ice shell (m)
Rc = Ro-1.60e5;         % core radius (m)
Ts = 100;               % surface temperature (K)
Tb = 270;               % basal (melting) temperature (K)
Qbelow = @(time) 0.0;   % basal heat flux supplied by the ocean (W/m^2)
relaxation_parameter = 1e-3;

if ~exist('nr','var')
    nr = 512;           % grid points in radial direction
end
maxiter = 1000;
seconds_in_year = 3.1558e7;
R = 8.314e-3;           % kJ/mol/K
E = 5e9;                % Young's modulus of ice (Pa)
nu = 0.3;               % Poisson ratio of ice
beta_w = 4e-10;         % compressibility of water (1/Pa)
alpha_l = 3e-5;         % linear thermal expansivity of ice (1/K)
rho_i = 900;            % density of ice (kg/m^3)
rho_w = 1000;           % density of water (kg/m^3)
Q = 40;                 % activation energy (kJ/mol)
mub = 1e14;             % basal viscosity (Pa s)
mu = @(T,stress) mub*exp(Q*(Tb-T)/R/Tb./T);
Cp = 2100;              % J/kg/K
Lf = 334e3;             % J/kg
k = @(T) 651./T;        % W/m/K

t_end = 1e6*seconds_in_year;
dtmax = 1e4*seconds_in_year;
dtmin = 3600;
profile_times = [0.01 0.02 0.05 0.1 0.2 0.5 1.0]*1e6*seconds_in_year;

grid_r = linspace(Ri,Ro,nr);
sigma_r_last = zeros(nr,1);
sigma_t_last = zeros(nr,1);
siiD_last = zeros(nr,1);
T_last = zeros(nr,1);
T_last(:) = solve_stefan_analytic(grid_r(end)-grid_r,k(Tb),rho_i,Cp,Lf,Tb,Ts);
er_last = zeros(nr,1);
et_last = zeros(nr,1);
ur_last = zeros(nr,1);
z_last = 0;
Pex_last = 0;

% The Stefan time of the initial condition (the age of the shell that the
% analytic profile corresponds to), as in solve_stefan_analytic.m
kappa = k(Tb)/rho_i/Cp;
f = @(lambda1) Lf*sqrt(pi)/Cp/(Tb-Ts) - exp(-lambda1^2)/(lambda1*erf(lambda1));
lambda1 = fzero(f,1.0);
t0 = (h0/2/lambda1/sqrt(kappa))^2;
fprintf('lambda1 = %.6f, Stefan time of the initial shell %.6e yr\n',lambda1,t0/seconds_in_year);

ts = zeros(0,9);   % time series
prof = {};         % profiles
iprof = 1;
time = 0;
ts(end+1,:) = [0 0 Ri 0 0 0 0 0 0];
prof{end+1} = struct('time',0,'r',grid_r','T',T_last,'sigma_r',sigma_r_last,'sigma_t',sigma_t_last,'ur',ur_last);

while time < t_end && (Ri-z_last > Rc)
    dt = dtmax;
    Tg = Tb-(T_last(2)-Tb);
    dTdr_b_last = (T_last(2)-Tg)/2/(grid_r(2)-grid_r(1));
    qb = -k(Tb)*dTdr_b_last;
    qb_net = qb - Qbelow(time+dt);
    if abs(qb_net/Lf/rho_i*dt) > (grid_r(2)-grid_r(1))/2
        dt = abs( (grid_r(2)-grid_r(1))/2/(qb_net/Lf/rho_i) );
    end
    dt = max(dt,dtmin);
    % do not step over the output times
    if iprof <= numel(profile_times) && time + dt > profile_times(iprof)
        dt = profile_times(iprof) - time;
    end
    qb_net = qb - Qbelow(time+dt);
    delta_rb = dt*qb_net/Lf/rho_i;
    z = z_last + delta_rb;

    new_grid_r = linspace(Ri-z,Ro,nr);
    [T_last,sigma_r_last,sigma_t_last,er_last,et_last] = interpolate_solution(new_grid_r,grid_r,T_last,sigma_r_last,sigma_t_last,er_last,et_last,Tb);
    grid_r = new_grid_r;

    H = zeros(size(T_last));
    [T,dTdotdr] = solve_temperature_shell(grid_r,T_last,Tb,Ts,k,rho_i,Cp,H,dt,delta_rb);

    converged = false;
    pex_store = zeros(maxiter,1);
    pexpost_store = zeros(maxiter,1);
    for iter=1:maxiter
        % The residual Pex_post(Pex) - Pex is linear in Pex (the viscosity
        % does not depend on the stress), so a secant step on the last two
        % iterates converges at once. (thickening_ice_shell.m relaxes with
        % relaxation_parameter for 10 iterations and then extrapolates from
        % all iterates, which stagnates for tight tolerances.)
        if iter>2
            r1 = pexpost_store(iter-1)-pex_store(iter-1);
            r2 = pexpost_store(iter-2)-pex_store(iter-2);
            if r1 == r2
                Pex = pex_store(iter-1);   % round-off level reached
            else
                Pex = pex_store(iter-1) - r1*(pex_store(iter-1)-pex_store(iter-2))/(r1-r2);
            end
        elseif iter>1
            Pex = Pex + relaxation_parameter*(Pex_post-Pex);
        else
            Pex = Pex_last;
        end

        visc_converged = false;
        ivisc = 1;
        while ~visc_converged && ivisc <= 100
            if ivisc == 1
                siiD = siiD_last;
            else
                siiD = siiD_post;
            end
            mu_node = mu(T,siiD);
            [sigma_r,sigma_t,sigma_rD,sigma_tD] = solve_stress_viscoelastic_shell(grid_r,mu_node,sigma_r_last,alpha_l*dTdotdr,-Pex,E,nu,dt);
            siiD_post = sqrt( 0.5*(sigma_rD.^2 + 2*sigma_tD.^2) );
            norm_change = min(norm(siiD_post-siiD)/norm(siiD),norm(siiD_post-siiD));
            if norm_change < 1e-4
                visc_converged = true;
            end
            ivisc = ivisc+1;
        end

        dT = T-T_last;
        dr1 = grid_r(2)-grid_r(1);
        dr2 = grid_r(3)-grid_r(1);
        L = [0 0 1; dr1^2 dr1 1; dr2^2 dr2 1];
        coef = L\T(1:3);
        dTdr_b = coef(2);
        dT(1) = delta_rb*dTdr_b;

        dsigma_t = sigma_t - sigma_t_last;
        dsigma_r = sigma_r - sigma_r_last;
        de_t = 1/E*(dsigma_t-nu*(dsigma_t+dsigma_r))+alpha_l*dT + dt/2*(sigma_tD./mu_node);
        de_r = 1/E*(dsigma_r-2*nu*dsigma_t)         +alpha_l*dT + dt/2*(sigma_rD./mu_node);
        er = er_last + de_r;
        et = et_last + de_t;
        ur = grid_r'.*et;

        Pex_post = Pex_last + 3*(Ri-z)^2/beta_w/((Ri-z)^3-Rc^3)*((z-z_last)*(rho_w-rho_i)/rho_w-(ur(1)-ur_last(1)));
        if abs( Pex_post-Pex )/abs(Pex) < pex_tolerance || abs(Pex_post-Pex) < 1e-3
            converged = true;
        elseif iter==maxiter
            error('Nonlinear loop failed to converge');
        end
        pex_store(iter) = Pex;
        pexpost_store(iter) = Pex_post;
        if converged
            break;
        end
    end

    sigma_r_last = sigma_r;
    sigma_t_last = sigma_t;
    siiD_last = siiD;
    T_last = T;
    er_last = er;
    et_last = et;
    z_last = z;
    ur_last = ur;
    Pex_last = Pex;
    time = time + dt;

    % time, freezing, inner radius of the grid, base and surface displacement,
    % overpressure, surface tangential stress, conducted basal heat flux, dt
    ts(end+1,:) = [time z Ri-z ur(1) ur(end) Pex sigma_t(end) qb dt]; %#ok<SAGROW>

    if iprof <= numel(profile_times) && time >= profile_times(iprof)*(1-1e-12)
        fprintf('time %.4f Myr: thickness %.1f m, Pex %.4e Pa, surface sigma_t %.4e Pa\n', ...
                time/seconds_in_year/1e6,Ro-(Ri-z),Pex,sigma_t(end));
        prof{end+1} = struct('time',time,'r',grid_r','T',T,'sigma_r',sigma_r,'sigma_t',sigma_t,'ur',ur); %#ok<SAGROW>
        iprof = iprof + 1;
    end
end

save(['pistes_reference' output_suffix '.mat'],'ts','prof','Ro','Ri','Rc','h0','t0','lambda1','seconds_in_year');

fid = fopen(['pistes_reference_timeseries' output_suffix '.txt'],'w');
fprintf(fid,'# PISTES reference (pistes_no_failure.m), Enceladus, h0 = %g m, Stefan time of the initial shell t0 = %.10e yr, overpressure tolerance %g\n',h0,t0/seconds_in_year,pex_tolerance);
fprintf(fid,'# 1: elapsed time (yr)  2: freezing z (m)  3: radius of the base of the grid Ri-z (m)  4: radial displacement of the base (m)  5: radial displacement of the surface (m)  6: ocean overpressure (Pa)  7: surface tangential stress (Pa)  8: conducted basal heat flux (W/m^2)  9: time step (yr)\n');
fprintf(fid,'%.10e %.10e %.10e %.10e %.10e %.10e %.10e %.10e %.10e\n',[ts(:,1)/seconds_in_year ts(:,2:8) ts(:,9)/seconds_in_year]');
fclose(fid);

fid = fopen(['pistes_reference_profiles' output_suffix '.txt'],'w');
fprintf(fid,'# PISTES reference profiles (pistes_no_failure.m), Ro = %g m\n',Ro);
fprintf(fid,'# 1: elapsed time (yr)  2: radius of the grid point (m)  3: depth Ro-r (m)  4: T (K)  5: sigma_r (Pa)  6: sigma_t (Pa)  7: u_r (m)\n');
for i=1:numel(prof)
    p = prof{i};
    fprintf(fid,'%.10e %.10e %.10e %.10e %.10e %.10e %.10e\n',[p.time/seconds_in_year*ones(size(p.r)) p.r Ro-p.r p.T p.sigma_r p.sigma_t p.ur]');
    fprintf(fid,'\n');
end
fclose(fid);
