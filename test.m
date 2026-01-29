clc;
close all;
clear all;
fs=1000;
t=0:1/fs:5-1/fs;
y1=3*sin(2*pi*50*t)+0.2*randn(1,length(t));
y2=3*cos(2*pi*50*t)+0.3*randn(1,length(t));

[pxy,w]=cpsd(y1,y2,hanning(200),0,2048,fs);

figure(1);
plot(w,abs(pxy));title("Ukrsteni spektar");

[mpxy,f1]=my_cpsd(y1,y2,hanning(200),0,2048,fs);


hold on;grid on;
plot(f1,abs(mpxy));legend("CPSD","MY CPSD");


energy_my_cpsd=sum(abs(mpxy).^2);
energy_cpsd=sum(abs(pxy).^2);

odnos=energy_my_cpsd/energy_cpsd;


disp("Energija cpsd:"+num2str(energy_cpsd));
disp("Energija mog cpsd: "+num2str(energy_my_cpsd));
disp("Odnos moj_cpsd/cpsd: "+num2str(odnos));



%% moj bafer test
clc
close all;
clear all;
test_vec=1:1:1000;
out=my_buffer(test_vec,100,20);
for i=1:13
    disp("Kolona "+num2str(i));
    out(i,:)
end
%% RazUmevanje CPSD
clc;
close all;
clear all;
fs=1000;
t=0:1/fs:5-1/fs;
y1=3*sin(2*pi*100*t)+15*randn(1,length(t));
y2=5*sin(2*pi*50*t)+1.3*randn(1,length(t));

length(t)

% 1) neki standardni slucaji 

% slucaj sa normalizovanim frekvencijama
%[pxy,w]=cpsd(y1,y2);
%plot(w,abs(pxy));grid on;


% u odnosu na frekvencije iz spektra ulaznih signala
% tj sa onom po kojoj su signali odabrani

%[pxy,f]=cpsd(y1,y2,[],[],[],fs);
% plot(f,abs(pxy));grid on;

% jos neki primeri  

%% 2)primeri visekanalanih signala

clc
clear all
close all
fs=1e3;
t=(0:1/fs:1-1/fs)';

q=2*sin(2*pi*[150 200].*t);
q=q+0.5*randn(size(q));

r = 2*sin(2*pi*[300 400].*t);
r = r+0.1*randn(size(r));

figure(1);
plot(t,q); grid on;

figure(2);
plot(t,r);grid on;

figure(3)
cpsd(q,r,bartlett(256),128,2048,fs,'mimo')

%% 3) fazno zakasnjeni signali 
clc
clear all
close all

Fs = 1000;
t = 0:1/Fs:0.296;

x = cos(2*pi*t*100)+0.25*randn(size(t));
tau = 1/400;
y = cos(2*pi*100*(t-tau))+0.25*randn(size(t));
figure(1)
cpsd(x,y,[],[],[],Fs)


[Cxy,F] = mscohere(x,y,[],[],[],Fs);

[Pxy,F] = cpsd(x,y,[],[],[],Fs);

figure(2);
subplot(2,1,1)
plot(F,Cxy);grid on;
title('Magnitude-Squared Coherence')

subplot(2,1,2)
plot(F,angle(Pxy));grid on;

hold on
plot(F,2*pi*100*tau*ones(size(F)),'--')
hold off

xlabel('Hz')
ylabel('\Theta(f)')
title('Cross Spectrum Phase')

%% 4) primer sa eksponencijalnim signalima
clc
clear all;
close all;

N = 100;
n = 0:N-1;

a = 0.8;
b = 0.9;

xa = a.^n;
xb = b.^n;

w = -pi:1/1000:pi;
wind = rectwin(N);
nove = 0;

[pxx,f] = cpsd(xa,xb,wind,nove,w);

nfac = 2*pi*N;

X = 1./(1-a*exp(-1j*w));
Y = 1./(1-b*exp( 1j*w));
R = X.*Y/nfac;

% ovo je sa logaritamskom skalom
semilogy(f/pi,abs(pxx))
hold on
semilogy(w/pi,abs(R))
hold off
legend('cpsd','Analytic')


















