function [lb,ub,dim,fobj] = Engineering_Problems(type)
switch type
    case 1 % Pressure vessel design problem
        fobj = @ pvd;
        lb =[0 0 10 10];
        ub = [99 99 200 200];
        dim = length(lb);
    case 2 % Three-bar truss design problem
        fobj = @ three_bar;
        lb = [0 0];
        ub = [1 1];
        dim = length(lb);
    case 3 % Welded beam design problem
        fobj = @ welded_beam;
        lb = [0.1 0.1 0.1 0.1];
        ub = [2 10 10 2];
        dim = length(lb);
    case 4 % Gear train design problem
        fobj = @ gear_train;
        lb = [12 12 12 12];
        ub= [60 60 60 60];
        dim = length(lb); 
    case 5 % Step-cone pulley problem
        fobj = @ Step_cone_pulley;
        lb=[0,0,0,0,0];
        ub=[60,60,90,90,90];
        dim=length(lb);
end

end

function fitness = pvd(x)
    x1= x(1);x2 = x(2);x3 = x(3);x4 = x(4);
    f = 0.6224*x1*x3*x4 + 1.7781*x2*x3^2+3.1661*x1^2*x4+19.84*x1^2*x3;
    panaty_factor = 10e100; % 按需修改
    %
    g1 = -x1+0.0193*x3;
    panalty_1 = panaty_factor*(max(0,g1))^2;
    g2 = -x2+0.00954*x3;
    panalty_2 = panaty_factor*(max(0,g2))^2;
    g3 = -pi*x3^2*x4 - (4/3)*pi*x3^3 + 1296000;
    panalty_3 = panaty_factor*(max(0,g3))^2;
    g4 = x4 - 240;
    panalty_4 = panaty_factor*(max(0,g4))^2;
    fitness = f + panalty_1 + panalty_2 + panalty_3 + panalty_4;
end

function fitness = three_bar(x)
    l = 100; P = 2; q = 2;
    x1= x(1);
    x2 = x(2);
    f = l*(2*sqrt(2)*x1+x2);
    panaty_factor = 10e100; % 按需修改
    %
    g1 = P*(sqrt(2)*x1+x2)/(sqrt(2)*x1^2+2*x1*x2)-q;
    penalty_g1 = panaty_factor*(max(0,g1))^2;
    g2 = P*(x2)/(sqrt(2)*x1^2+2*x1*x2)-q;
    penalty_g2 = panaty_factor*(max(0,g2))^2;
    g3 = P/(sqrt(2)*x2+x1)-q;
    penalty_g3 = panaty_factor*(max(0,g3))^2;
    fitness = f+penalty_g1+penalty_g2+penalty_g3;
end

function fitness = welded_beam(x)
    P = 6000;
    L=14;
    E=30e6;
    G = 12e6;
    tmax=13600;
    sigma_max=30000;
    deta_max=0.25;
    x1= x(1);
    x2 = x(2);
    x3 = x(3);
    x4 = x(4);
    % M
    M=P*(L+0.5*x2);
    % R
    r1 = (x2^2)/4;
    r2 = ((x1+x3)/2)^2;
    R = (r1+r2)^0.5;
    % J
    j1=sqrt(2)*x1*x2;
    j2 = (x2^2)/12;
    j3 = ((x1+x3)/2)^2;
    J=2*(j1*(j2+j3));
    %
    sigma_x=6*P*L/(x4*x3^2);
    deta_x = 4*P*L^3/((E*x4)*(x3^3));
    % Pc
    p1 = (4.013*E*((x3^2)*(x4^6)/36)^0.5)/(L^2);
    p2 = (x3/(2*L))*(E/(4*G))^0.5;
    Pc = p1*(1-p2);
    %
    t_1 =  P/(sqrt(2*x1*x2));
    t_2 = M*R/J;
    t=((t_1)^2 + 2*t_1*t_2*(x2/(2*R))+(t_2)^2)^0.5;
    % 目标函数
    f = 1.10471*(x1^2)*x2+0.04811*x3*x4*(14+x2);
    panaty_factor = 10e100; % 按需修改
    % g1
    g1 = t-tmax;
    penalty_g1 = panaty_factor*(max(0,g1))^2;
    % g2
    g2 = sigma_x-sigma_max;
    penalty_g2 = panaty_factor*(max(0,g2))^2;
    % g3
    g3 = deta_x - deta_max;
    penalty_g3 = panaty_factor*(max(0,g3))^2;
    % g4
    g4 = x1-x4;
    penalty_g4 = panaty_factor*(max(0,g4))^2;
    % g5
    g5 = P - Pc;
    penalty_g5 = panaty_factor*(max(0,g5))^2;
    % g6
    g6 = 0.125-x1;
    penalty_g6 = panaty_factor*(max(0,g6))^2;
    % g7
    g7 =1.10471*(x1^2)*x2+0.04811*x3*x4*(14+x2)-5;
    penalty_g7 = panaty_factor*(max(0,g7))^2;
    %
    fitness = f+penalty_g1+penalty_g2+penalty_g3+penalty_g4+penalty_g5 +penalty_g6+penalty_g7;
end

function fitness = speed_reducer(x)
    x1= x(1);
    x2 = x(2);
    x3 = x(3);
    x4 = x(4);
    x5 = x(5);
    x6 = x(6);
    x7 = x(7);
    % 目标函数
    f = 0.7854*x1*x2^2*(3.3333*x3^2 + 14.9334*x3 - 43.0934) -...
        1.508*x1*(x6^2 + x7^2) + 7.4777*(x6^3+x7^3) + 0.7854*(x4*x6^2 + x5*x7^2);
    
    panaty_factor = 10e100; % 按需修改
    %  g1
    g1 = (27/(x1*x2^2*x3))-1 ;
    penalty_g1 = panaty_factor*(max(0,g1))^2;
    %  g2
    g2 = (397.5/(x1*x2^2*x3^2)) - 1;
    penalty_g2 = panaty_factor*(max(0,g2))^2;
    %  g3
    g3 = (1.93*x4^3/(x2*x3*x6^4)) - 1;
    penalty_g3 = panaty_factor*(max(0,g3))^2;
    %  g4
    g4 = (1.93*x5^3/(x2*x3*x7^4)) - 1;
    penalty_g4 = panaty_factor*(max(0,g4))^2;
    %  g5
    g5 = (1/(110*x6^3))*(((745*x4/(x2*x3))^2 + 16.9*1e6)^0.5)-1;
    penalty_g5 = panaty_factor*(max(0,g5))^2;
    %  g6
    g6 = (1/(85*x7^3))*(((745*x5/(x2*x3))^2 + 157.5*1e6)^0.5)-1;
    penalty_g6 = panaty_factor*(max(0,g6))^2;
    %  g7
    g7 = (x2*x3/40) - 1;
    penalty_g7 = panaty_factor*(max(0,g7))^2;
    %  g8
    g8 = (5*x2/x1) - 1;
    penalty_g8 = panaty_factor*(max(0,g8))^2;
    %  g9
    g9 = (x1/(12*x2)) - 1;
    penalty_g9 = panaty_factor*(max(0,g9))^2;
    % g10
    g10 = ((1.5*x6+1.9)/(x4)) - 1;
    penalty_g10 = panaty_factor*(max(0,g10))^2;
    % g11
    g11 = ((1.1*x7+1.9)/(x5)) - 1;
    penalty_g11 = panaty_factor*(max(0,g11))^2;
    %
    fitness = f+penalty_g1 + penalty_g2 + penalty_g3 + penalty_g4 + penalty_g5 + penalty_g6 + penalty_g7 +...
        penalty_g8 + penalty_g9 + penalty_g10 + penalty_g11;
end


function fitness = gear_train(x)
    x = round(x);
    fitness=(1/6.931-(x(2)*x(3)/(x(1)*x(4))))^2;
end

function fitness=Step_cone_pulley(x)
    panalty_factor = 10e9; %惩罚因子
    
    d1 = x(1)*1e-3; d2 = x(2)*1e-3; d3 = x(3)*1e-3; d4 = x(4)*1e-3; w = x(5)*1e-3;
    N = 350; N1 = 750; N2 = 450; N3 = 250; N4 = 150;
    rho = 7200; a = 3; mu = 0.35; s = 1.75*1e6; t = 8*1e-3;
    
    % 约束
    C1 = pi*d1/2*(1+N1/N)+(N1/N-1)^2*d1^2/(4*a)+2*a;
    C2 = pi*d2/2*(1+N2/N)+(N2/N-1)^2*d2^2/(4*a)+2*a;
    C3 = pi*d3/2*(1+N3/N)+(N3/N-1)^2*d3^2/(4*a)+2*a;
    C4 = pi*d4/2*(1+N4/N)+(N4/N-1)^2*d4^2/(4*a)+2*a;
    R1 = exp(mu*(pi-2*asin((N1/N-1)*d1/(2*a))));
    R2 = exp(mu*(pi-2*asin((N2/N-1)*d2/(2*a))));
    R3 = exp(mu*(pi-2*asin((N3/N-1)*d3/(2*a))));
    R4 = exp(mu*(pi-2*asin((N4/N-1)*d4/(2*a))));
    P1 = s*t*w*(1-exp(-mu*(pi-2*asin((N1/N-1)*d1/(2*a)))))*pi*d1*N1/60;
    P2 = s*t*w*(1-exp(-mu*(pi-2*asin((N2/N-1)*d2/(2*a)))))*pi*d2*N2/60;
    P3 = s*t*w*(1-exp(-mu*(pi-2*asin((N3/N-1)*d3/(2*a)))))*pi*d3*N3/60;
    P4 = s*t*w*(1-exp(-mu*(pi-2*asin((N4/N-1)*d4/(2*a)))))*pi*d4*N4/60;
    
    g(1) = -R1+2;
    g(2) = -R2+2;
    g(3) = -R3+2;
    g(4) = -R4+2;
    g(5) = -P1+(0.75*745.6998);
    g(6) = -P2+(0.75*745.6998);
    g(7) = -P3+(0.75*745.6998);
    g(8) = -P4+(0.75*745.6998);
    h(1) = C1-C2;
    h(2) = C1-C3;
    h(3) = C1-C4;
    % 罚函数
    panalty=panalty_factor*(sum(g(g>0).^2) + sum(h(h~=0).^2));
    
    % 目标函数
    f = rho*w*pi/4*(d1^2*(1+(N1/N)^2)+d2^2*(1+(N2/N)^2)+d3^2*(1+(N3/N)^2)+d4^2*(1+(N4/N)^2));
    fitness=f+panalty;
end