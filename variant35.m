function variant35
% Вариант 35. Моделирование систем и процессов.
% MATLAB + Control System Toolbox. Запуск: variant35
clc; close all;
%% 1. Исследование устойчивости объекта
W2 = tf([8 1],[3 1]); W3 = tf([2 1],[10 1]);
L1 = series(W2,W3); H = feedback(L1,1);
w = logspace(-3,2,5000);
figure; nyquist(L1,w); grid on;
figure; margin(L1); grid on;
for tau = [11 7 6.8]
    W1 = tf(1,1,'InputDelay',tau);
    L2 = series(W1,H);
    [Gm,Pm] = margin(L2);
    fprintf('tau=%g; Gm=%.3f dB\n',tau,20*log10(Gm));
    if tau == 7, continue; end
    figure; nyquist(L2,w); grid on;
    figure; margin(L2); grid on;
end
%% 2–3. Модель и переходная характеристика объекта
[t,h0] = calc(5,0,0,1,0,false,0.005);
[~,h1] = calc(9,0,0,1,0,false,0.005);
figure; plot(t,h0,'--',t,h1,'-'); grid on;
xlim([0 85]); xlabel('t, с'); ylabel('x(t)');
legend('До коррекции','После коррекции');
%% 4–5. Аналитическая проверка и идентификация
k0 = 2/3;
fprintf('Начальное значение: 0; конечное: %.6f\n',k0);
% Касательная в точке максимального наклона.
vh = gradient(h1,t);
[vmax,i] = max(vh); tau0 = t(i)-h1(i)/vmax;
T0 = k0/vmax;
fprintf('tau0=%.4f; T0=%.4f; kp0=%.4f; Ti0=%.4f\n', ...
    tau0,T0,T0/(k0*tau0),tau0+0.33*T0);
figure; plot(t,h1,'b','LineWidth',1.4); hold on;
plot(t,h1(i)+vmax*(t-t(i)),'--'); yline(k0,':');
xline(tau0,':'); xline(tau0+T0,':');
xlim([0 40]); ylim([0 0.8]); grid on;
xlabel('t, с'); ylabel('x(t)');
%% 6. Поиск настроечных параметров ПИ-регулятора
kp0 = 1.7279616413563; Ti0 = 10.5129493897024;
v = log([kp0,kp0/Ti0]);
opt = optimset('TolX',1e-7,'TolFun',1e-8);
for dt = [0.04 0.02 0.01 0.005]
    [v,J] = fminsearch(@(v) criterion(v,dt),v,opt);
    a = exp(v);
    fprintf('%.4f %.4f %.5f %.4f\n',dt,a(1),a(2),J);
end
kp = 1.39; Ti = 11.34; dt = 0.005;
[t,x0] = calc(9,kp0,kp0/Ti0,1,0,true,dt);
[~,xr] = calc(9,kp,kp/Ti,1,0,true,dt);
[~,xz] = calc(9,kp,kp/Ti,0,1,true,dt);
figure; plot(t,x0); grid on; xlim([0 100]);
figure; plot(t,xr); grid on; xlim([0 100]);
figure; plot(t,xz); grid on; xlim([0 100]);
fprintf('J начальное = %.4f\n',trapz(t,(1-x0).^2));
fprintf('J оптимальное = %.4f\n',trapz(t,(1-xr).^2));
fprintf('J возмущение = %.4f\n',trapz(t,xz.^2));
% Проверка сходимости при уменьшении шага.
[tc,xc] = calc(9,kp,kp/Ti,1,0,true,0.0025);
fprintf('J при dt=0.0025 = %.4f\n',trapz(tc,(1-xc).^2));
% Запасы устойчивости полной системы (частотный отклик без Паде).
p = tf('s'); W4 = tf(2,[9 9 1]);
wr = kp*(1+1/(Ti*p));
w = logspace(-4,2,50000);
L = reshape(freqresp(H,w),[],1).*exp(-1i*6.8*w(:));
G = L./(1+L).*reshape(freqresp(W4,w),[],1);
R = reshape(freqresp(wr,w),[],1).*G;
[gm,pm] = margin(abs(R),unwrap(angle(R))*180/pi,w(:));
fprintf('Запасы системы: %.2f дБ; %.2f град.\n',20*log10(gm),pm);
end

function [t,x] = calc(B,kp,ki,r,z,closed,dt)
    A = [-6/23 -4/23 0 0;
         -5/46 -11/46 0 0;
         0 0 0 1;
         -10/207 24/207 -1/9 -B/9];
    U = [5/23 0; 4/23 0; 0 0; 16/207 2/9];
    sys = ss(A,U,eye(4),zeros(4,2));
    sd = c2d(sys,dt,'zoh');
    [Ad,Bd] = ssdata(sd);
    t = (0:round(300/dt))'*dt;
    n = length(t); m = round(6.8/dt);
    s = zeros(4,1); buf = zeros(n,1);
    x = zeros(n,1); integ = 0;
    for i = 1:n
        d = 0;
        if i > m
            d = buf(i-m);
        end
        q = (8*d - 5*s(1) + 12*s(2))/23;
        x(i) = s(3); e = r - x(i);
        if closed
            y = kp*e + ki*integ;
        else
            y = r;
        end
        buf(i) = y - q;
        integ = integ + dt*e;
        s = Ad*s + Bd*[d;z];
    end
end

function J = criterion(v,dt)
    a = exp(v);
    [t,x] = calc(9,a(1),a(2),1,0,true,dt);
    J = trapz(t,(1-x).^2);
    if ~isfinite(J), J = realmax; end
end
