clc
clear all
close all

V = 550e3; %Voltage in V
N = 15; %Number of elements

rD0 = 15e-3; %Inner radius of design in m
rD1 = 22e-3; %Outer radius of design  in m
r0 = (rD1-rD0)/N; %Thickness of test specimen in m
dr = r0; %Thickness of single element


l0 = 5; %Lengh of side of test
li = 50000; %Lengh of design

ri = rD0 + dr/2 + (dr .* [0:N-1]); %Center radii of elements

beta_e = 25;
beta_t = 3;
C0 = -log(0.999)/(165.^beta_e.*(30^beta_t)); %C0 for a reliability of 0.999 after 30yr @ 165 kV/mm

%% Find C(Theta)
%Cylindrical specimens and cylindrical design
C = C0 * (ri/r0) * (li/l0);

Rp_tot = [];
Rs_tot = [];

t_d = linspace(0.1,50,25); %Number of yrs

for z = 1:length(t_d)
    %% Number of lambdas/field distributions to calculate
    for k = 0:N-1
        nL(k+1) = (N-k)*nchoosek(N,k);
    end
    nL = sum(nL);

    %% Combinations of failed elements and their field distribution
    for i = 0:N-1 %For n = 0:N-1 elements failed
        X = nchoosek([1:N],i);
        for j = 1:size(X,1) %For each possible combination of n elements failed
            xk = X(j,:); %Select one case
            Eik(i+1,j,:) = FailFieldRedistribution(V,rD0,rD1,N,xk); %Find field distribution
            Eik(i+1,j,xk) = 0;
            E = reshape(Eik(i+1,j,:),1,N) / 1e6; %Field in kV/mm
            R(i+1,j,:) = exp(-C.*E.^beta_e.*(t_d(z)^beta_t)); %Reliability @yr
            h0(i+1,j,:) = C .* (E.^beta_e) .* beta_t; %Hazard
            lambda(i+1,j,:) = reshape(h0(i+1,j,:),1,N) .* t_d(z)^(beta_t-1);%failure rate @yr
            ((z-1)/length(t_d) + 1/length(t_d)*size(find(lambda>0),1)/nL) %Monitor progress
        end
    end

    %% Find failure rate of agglomerates of states
    for i = 1:N
        l = reshape(lambda(i,:,:),1,size(lambda,2)*size(lambda,3));
        L(i) = sum(l);
    end

    %% Solve differential equation system
    dmn = [1 N];

    syms('P%d(t)',dmn);
    A = diag(-L) + diag(L(1:end-1),-1);

    Y = P.';
    odes = diff(Y,t) == A*Y;

    BoundCond = Y(0) == [1;zeros(N-1,1)];
    P = dsolve(odes,BoundCond);

    Rs = matlabFunction(P.P1);
    Rp = 0;
    for i = 1:N
        my_idx = ['P',num2str(i)];
        Rp = Rp + P.(my_idx);
    end
    Rp = matlabFunction(Rp);

    Rs_tot = [Rs_tot double(Rs(t_d(z)))]; %Reliability in series
    Rp_tot = [Rp_tot double(Rp(t_d(z)))]; %Reliability in parallel

    plot(t_d(1:z),Rs_tot)
    hold on
    plot(t_d(1:z),Rp_tot)
    hold off
    grid on
    xlim([t_d(1) t_d(end)])
    pause(0.1)

    % plot(t_d(1:z),log(Rs_tot).^(1/beta_t)) %Linear plot
    % hold on
    % plot(t_d(1:z),log(Rp_tot).^(1/beta_t))

    clear lambda

end

%% Fit results
[xData, yData] = prepareCurveData( t_d, Rs_tot );
% Set up fittype and options.
ft = fittype( 'power2' );
opts = fitoptions( 'Method', 'NonlinearLeastSquares' );
opts.Display = 'Off';
opts.StartPoint = [1 0 1];
% Fit model to data.
[fs, gof] = fit( xData, yData, ft, opts );
hold on
% plot(t_d,fs(t_d))
Ls = (-0.001/fs.a)^(1/fs.b)

[xData, yData] = prepareCurveData( t_d, Rp_tot );
% Set up fittype and options.
ft = fittype( 'power2' );
opts = fitoptions( 'Method', 'NonlinearLeastSquares' );
opts.Display = 'Off';
opts.StartPoint = [1 0 1];
% Fit model to data.
[fp, gof] = fit( xData, yData, ft, opts );
hold on
% plot(t_d,fp(t_d))
Lp = (-0.001/fp.a)^(1/fp.b)

plot(t_d,0.999.*ones(1,length(t_d)),'--k')%

xlabel('Time (years)')
ylabel('Reliability R(t)')
ylim([0.99 1.001])
set(gcf, 'Position', [100 100 400 250])
legend('Series','Load Sharing','R_d = 99.9%','Location','sw')
