%///////////////////////////////////////%
%Orginalni naziv fajla: praksa_IMP_24_25_RL_vibracije.m
%Skriptu pisao: Rastko Lazarević, 3. godina ETF na modulu za Signale i
%sisteme
%e-mail: lazarevicc.r@gmail.com
%Mentor: Đorđe Rađenović
%Svrha: praksa IMP
%Datum: novembar(2024) - januar(2025)

%///////////////////////////////////////%
%u skolpu ove skripte neophodne su i:
%find_freq_ind.m
%my_buffer.m
%my_cpsd.m
%my_dft.m
%my_dft_one.m
%my_fft.m
%plot_interval.m
%prepare_fft_interval.m

%Vibracije_CrossSpectrum.mat
%/////////////////////////////////////////%


%% 1. OBRADA SIGNALA SA SENZORA KOJI PRATE RAD TURBINE
%///////////////////////////////////////
%///////////////////////////////////////
clc;
clear all;
close all;

%Vršimo spektralnu anlizu signala samo sa nultog kanala
%Rezultati će na sličan način odgovarati i signalu sa prvog kanala

data=load('Vibracije_CrossSpectrum.mat');
%oduzimamo srednju vrednost signalima, tj DC komponentu
%zbog lakše analize
ch_zero=data.ch0;
ch_zero=ch_zero-mean(ch_zero);

ch_one=data.ch1;
ch_one=ch_one-mean(ch_one);

sec=150;    % sekunda koju analiziramo, koristi se u različitim delovima koda
time=308;   % vreme trajanja signala
Nps=2000;   % broj odbiraka po sekundi
Ts=1/Nps;   % perioda odabiranja
Fs=1/Ts;    % frekvencija odabiranja
Nfft=2048;  % broj tačaka za fft koji ćemo često koristiti


speed=data.spd0; % signal sa senzora koji meri brzinu obrtanja turbine obrt/min
frequency=speed/60; % frekvencija obrtanja

t=(0:time*Nps-1)*Ts;

y=[];
for i=1:time
    y=[y,ch_zero(i,:)];
end

%% 2.Vremenski domen signala na intervalu [a,b] i njegov FFT
%///////////////////////////////////////

a=48;
b=51;

figure(1);
subplot(2,1,1);
plot_interval(t,y,a,b);grid on;

%računanje spektar signala na datom intervalu

x_segment=prepare_fft_interval(t,y,a,b);
N=length(x_segment);
N_2=2^nextpow2(N);

X_segment=fft(x_segment,N_2)/N;

X_segment(2:N_2/2)=2*X_segment(2:N_2/2);
f_n=0:Fs/N_2:Fs/2;

subplot(2,1,2);
plot(f_n,abs(X_segment(1:N_2/2+1)));grid on;

xlim([0 100]);
ylim([0 45]);
title("SPEKTAR siganala na segmentu ["+string(a)+","+string(b)+"]s");ylabel("|X(f)|");xlabel("f[Hz]");

%% 3.FFT analiza na 2000 odbiraka, tj. po 1s odabiranja; FFT u 2048 tačaka
%MATLAB FFT algoritam
%///////////////////////////////////////

x_zero=ch_zero(sec,:);
x_zero2=ch_zero(sec+1,:);

x_one=ch_one(sec,:);
x_one2=ch_one(sec+1,:);

%koristimo x_zero

X_zero=fft(x_zero,Nfft)/length(x_zero);
X_zero(2:Nfft/2+1)=2*X_zero(2:Nfft/2+1);

figure(2);
f=0:Fs/Nfft:Fs/2;
plot(f,abs(X_zero(1:Nfft/2+1)));grid on;
title("MATLAB FFT");ylabel("|X(f)|");xlabel("f(Hz)");

%% 4.MY-DFT algoritam na 2000 odbiraka
%prva verzija DFT algoritma, po definiciji DFT-a
%DFT u 2048 tacaka
%///////////////////////////////////////

my_dft_res=my_dft(x_zero,Ts,Nfft)/length(x_zero);
my_dft_res(2:Nps/2+1)=2*my_dft_res(2:Nps/2+1);
f1=0:Fs/Nps:Fs/2;

figure(3);
plot(f1,abs(my_dft_res(1:Nps/2+1)));grid on;hold on;
title("MY DFT - "+string(sec)+"s");ylabel("|X(f)|");xlabel("f(Hz)");
xlim([0 200])

%dodajemo flag za frekvenciju okretanja u datoj sekundi
frequency_in_sec=frequency(sec);
stem(frequency_in_sec,max(abs(my_dft_res)),'r')
legend("spektar siganal","frekvencija obrtanja motora u "+string(sec)+"s");

%% 5.MY-DFT-ONE algoritam na 2000 odbiraka
%druga verzija DFT algoritma, sa matlabovom matricom rotacionih faktora
%DFT 2048 tačaka
%///////////////////////////////////////

my_dft_one_res=my_dft_one(x_zero,Ts,Nfft)/length(x_zero);
my_dft_one_res(2:Nps/2+1)=2*my_dft_one_res(2:Nps/2+1);
f2=0:Fs/Nps:Fs/2;

figure(4);
plot(f2,abs(my_dft_res(1:Nps/2+1)));grid on;
title("MY DFT ONE- "+string(sec)+"s");ylabel("|X(f)|");xlabel("f(Hz)");

%% 6.MY FFT algoritam
%moja verzija FFT algoritmа
%///////////////////////////////////////
%FFT u 2048 tačaka

my_fft_res=my_fft(x_zero,Nfft)/length(x_zero);

my_fft_res(2:Nfft/2+1)=2*my_fft_res(2:Nfft/2+1);
f3=0:Fs/Nfft:Fs/2;

figure(5);
plot(f3,abs(my_fft_res(1:Nfft/2+1)));grid on;hold on;
title("MY FFT- "+string(sec)+"s");xlabel("f[Hz]");ylabel("|X(f)|");

%% 7.OBRADA signala funkcijama Hanning  ---->   spectar leakage
%Smanjivanje efekta curenja spektra uz pomoć funkcija tipa Hanning
%///////////////////////////////////////

w_han=hann(Nps)';
w_han_norm=w_han/sqrt(sum(w_han.^2))*sqrt(Nps);

x_han=w_han.*x_zero;
x_han_norm=w_han_norm.*x_zero;


figure(6);subplot(2,1,1);
plot(t(1:Nps),x_han);grid on;
title("Obrada funkcijom Hanning - "+string(sec)+"s");ylabel("w(t)= x(t)hann(t)");xlabel("t[s]");

X_han=fft(x_han,Nfft)/length(x_han);
X_han(2:Nfft/2+1)=2*X_han(2:Nfft/2+1);

X_han_norm=fft(x_han_norm,Nfft)/length(x_han_norm);
X_han_norm(2:Nfft/2+1)=2*X_han_norm(2:Nfft/2+1);

subplot(2,1,2);
plot(Fs/Nfft*(0:Nfft/2),abs(X_han(1:Nfft/2+1)));grid on;hold on;
plot(Fs/Nfft*(0:Nfft/2),abs(X_han_norm(1:Nfft/2+1)));
legend("Bez normiranja","Sa normiranjem");

ylabel("|W(f)|");xlabel("f(Hz)");

%% 8.OBRADA signala funkcijama Hamming  ---->   spectar leakage
%Smanjivanje efekta curenja spektra uz pomoć funkcija tipa Hamming
%///////////////////////////////////////

w_ham=hamming(Nps)';
w_ham_norm=w_ham/sqrt(sum(w_ham.^2))*sqrt(Nps);

x_ham=w_ham.*x_zero;
x_ham_norm=w_ham_norm.*x_zero;

figure(7);subplot(2,1,1);
plot(t(1:Nps),x_ham);grid on;
title("Obrada funkcijom Hamming - "+string(sec)+"s");ylabel("w(t)= x(t)hann(t)");xlabel("t[s]");

X_ham=fft(x_ham,Nfft)/length(x_ham);
X_ham(2:Nfft/2+1)=2*X_ham(2:Nfft/2+1);

X_ham_norm=fft(x_ham_norm,Nfft)/length(x_ham_norm);
X_ham_norm(2:Nfft/2+1)=2*X_ham_norm(2:Nfft/2+1);

subplot(2,1,2);
plot(Fs/Nfft*(0:Nfft/2),abs(X_ham(1:Nfft/2+1)));grid on;hold on;
plot(Fs/Nfft*(0:Nfft/2),abs(X_ham_norm(1:Nfft/2+1)))
legend("Bez normiranja","Sa normiranjem");

ylabel("|W(f)|");xlabel("f(Hz)");

%% 9.OBRADA signala funkcijama Blackmain  ---->   spectar leakage
%Smanjivanje efekta curenja spektra uz pomoć funkcija tipa Blackmain
%///////////////////////////////////////

w_b=blackman(Nps)';
w_b_norm=w_b/sqrt(sum(w_b.^2))*sqrt(Nps);

x_b=w_b.*x_zero;
x_b_norm=w_b_norm.*x_zero;


figure(8);subplot(2,1,1);
plot(t(1:Nps),x_b);grid on;
title("Obrada funkcijom Blackmain - "+string(sec)+"s");ylabel("w(t)= x(t)hann(t)");xlabel("t[s]");

X_b=fft(x_b,Nfft)/length(x_b);
X_b(2:Nfft/2+1)=X_b(2:Nfft/2+1)*2;

X_b_norm=fft(x_b_norm,Nfft)/length(x_b_norm);
X_b_norm(2:Nfft/2+1)=X_b_norm(2:Nfft/2+1)*2;

subplot(2,1,2);
plot(Fs/Nfft*(0:Nfft/2),abs(X_b(1:Nfft/2+1)));grid on;hold on;
plot(Fs/Nfft*(0:Nfft/2),abs(X_b_norm(1:Nfft/2+1)));grid on;
legend("Bez normiranja","Sa normiranjem");


ylabel("|W(f)|");xlabel("f(Hz)");

%% 10.OBRADA signala funkcijama Flat Top  ---->   amplitude precision
%Smanjivanje efekta curenja spektra uz pomoć funkcija tipa Flat Top
%akcenat na preciznosti amplitude
%///////////////////////////////////////

w_ft=flattopwin(Nps)';
w_ft_norm=w_ft/sqrt(sum(w_ft.^2))*sqrt(Nps);

x_ft=w_ft.*x_zero;
x_ft_norm=w_ft_norm.*x_zero;

figure(9);subplot(2,1,1);
plot(t(1:Nps),x_ft);grid on;
title("Obrada funkcijom Flat Top - "+string(sec)+"s");ylabel("w(t)= x(t)hann(t)");xlabel("t[s]");

X_ft=fft(x_ft,Nfft)/length(x_ft);
X_ft(2:Nfft/2+1)=2*X_ft(2:Nfft/2+1);

X_ft_norm=fft(x_ft_norm,Nfft)/length(x_ft_norm);
X_ft_norm(2:Nfft/2+1)=2*X_ft_norm(2:Nfft/2+1);

subplot(2,1,2);
plot(Fs/Nfft*(0:Nfft/2),abs(X_ft(1:Nfft/2+1)));grid on;hold on;
plot(Fs/Nps*(0:Nfft/2),abs(X_ft_norm(1:Nfft/2+1)));
legend("Bez normiranja", "Sa normiranjem");

ylabel("|W(f)|");xlabel("f(Hz)");

%% 11.Učestanost obrtanja turbine tokom vremena
%Prikaz zavisnosti frekvencije obrtanja motora od vremana
%///////////////////////////////////////

t=linspace(1,time,time);
figure(10);plot(t,frequency,'r');grid on;
title("Frekvencija obrtanja turbine");
xlabel("t[s]");ylabel("Učestanost [Hz]");
xlim([0 308]);


%% 12.TEST FFT/MY_FFT/MY_DFT
%///////////////////////////////////////

%test signali
in1=[x_zero zeros(1,48)];
t=0:Ts:2048*Ts-Ts;
in2=sin(2*pi*50*t)+2*sin(2*pi*100*t)+4*sin(2*pi*200*t);
in3=(heaviside(t)-heaviside(t-0.5))*5;

test_vector=in2;
Ntest=length(test_vector);
f_test=Fs/Ntest*(0:Ntest/2);

MatFFT=fft(test_vector,Ntest)/length(test_vector);
MyFFT=my_fft(test_vector,Ntest)/length(test_vector);
MyDFT=my_dft(test_vector,Ts,Ntest)/length(test_vector);

MatFFT(2:Ntest/2+1)=2*MatFFT(2:Ntest/2+1);
MyFFT(2:Ntest/2+1)=2*MyFFT(2:Ntest/2+1);
MyDFT(2:Ntest/2+1)=2*MyDFT(2:Ntest/2+1);

figure(11);grid on
title("Poredjenje prema amplitudi");
scatter(f_test,abs(MatFFT(1:Ntest/2+1)));xlabel("f[Hz]");ylabel("|X(f)|");hold on;grid on;
scatter(f_test,abs(MyFFT(1:Ntest/2+1)),'*');xlabel("f[Hz]");ylabel("|X(f)|");hold on;
scatter(f_test,abs(MyDFT(1:Ntest/2+1)),'x');xlabel("f[Hz]");ylabel("|X(f)|");hold on;
legend("FFT-mathworks","MyFFT","MyDFT");

figure(12);grid on;
title("Poredjenje prema fazi");
scatter(f_test,unwrap(angle(MatFFT(1:Ntest/2+1))));xlabel("f[Hz]");ylabel("arg{X(f)}");hold on;grid on;
scatter(f_test,unwrap(angle(MyFFT(1:Ntest/2+1))),'*');xlabel("f[Hz]");ylabel("arg{X(f)}");hold on;
scatter(f_test,unwrap(angle(MyDFT(1:Ntest/2+1))),'x');xlabel("f[Hz]");ylabel("arg{X(f)}");hold on;
legend("FFT-mathworks","MyFFT","MyDFT");


%% 13.Sa prozorskim funkcijama, bez normalizacije energije
%///////////////////////////////////////

f_compare=0:Fs/Nfft:Fs/2;
figure(13);
title("Spektri signala");
plot(f_compare,abs(X_zero(1:Nfft/2+1)));hold on;grid on;
plot(f_compare,abs(X_ham(1:Nfft/2+1)));hold on;
plot(f_compare,abs(X_han(1:Nfft/2+1)));hold on;
plot(f_compare,abs(X_ft(1:Nfft/2+1)));hold on;
plot(f_compare,abs(X_b(1:Nfft/2+1)));hold on;
xlabel("f[Hz]");ylabel("|X(f)|")
legend("Obicni spektar","Hamming","Hanning","Flat-Top","Blackman");
hold off;
xlim([0 100]);

%% 14.Numerička analiza ukupne energije signala
%///////////////////////////////////////

% bez normalizacije
energy_org=sum(abs(X_zero).^2);
energy_ham=sum(abs(X_ham).^2);
energy_han=sum(abs(X_han).^2);
energy_ft=sum(abs(X_ft).^2);
energy_b=sum(abs(X_b).^2);

disp("Energija originalnog signala: "+ num2str(energy_org));
disp("Energije signala nakon prozorovanja: ");
disp("Haming: "+num2str(energy_ham));
disp("Haning: "+num2str(energy_han));
disp("Flat Top: "+num2str(energy_ft));
disp("Blackman: "+num2str(energy_b));

% sa normalizacijom
energy_ham_norm=sum(abs(X_ham_norm).^2);
energy_han_norm=sum(abs(X_han_norm).^2);
energy_ft_norm=sum(abs(X_ft_norm).^2);
energy_b_norm=sum(abs(X_b_norm).^2);

disp("Energije signala nakon prozorovanja i normalizacije: ");
disp("Haming: "+num2str(energy_ham_norm));
disp("Haning: "+num2str(energy_han_norm));
disp("Flat Top: "+num2str(energy_ft_norm));
disp("Blackman: "+num2str(energy_b_norm));

%primetimo da je energija takvih signala nešto veca od energije orginalnog
%signala, to uz mnozenje sa dodatinim korektivnim faktorom lako možemo rešiti

%% 15.Poredjenje sa normiranim  energijama
%///////////////////////////////////////

f_compare=0:Fs/Nfft:Fs/2;
figure(14);
title("Spektri signala");
plot(f_compare,abs(X_zero(1:Nfft/2+1)));hold on;grid on;
plot(f_compare,abs(X_ham_norm(1:Nfft/2+1)));hold on;
plot(f_compare,abs(X_han_norm(1:Nfft/2+1)));hold on;
plot(f_compare,abs(X_ft_norm(1:Nfft/2+1)));hold on;
plot(f_compare,abs(X_b_norm(1:Nfft/2+1)));hold on;
xlabel("f[Hz]");ylabel("|X(f)|")
legend("Obicni spektar","Hamming","Hanning","Flat-Top","Blackman");
hold off;
xlim([0 100]);

%% 16.CPSD analiza u sec-toj sekundi
%///////////////////////////////////////

sec=1; %izaberi sekundu

x_zero=ch_zero(sec,:);
x_zero2=ch_zero(sec+1,:);
x_one=ch_one(sec,:);
x_one2=ch_one(sec+1,:);

tst_zero=[x_zero x_zero2];
tst_one=[x_one x_one2];

M=200;  %sirina prozora
S=100;  %preklapanje medju prozorima

[pxy,w]=cpsd(tst_one,tst_zero,hanning(M),S,Nfft,Fs);
[mpxy,f1]=my_cpsd(tst_one,tst_zero,hanning(M),S,Nfft,Fs);

figure(15);
plot(w,angle(pxy)*180/pi);title("Ukrsteni spektar-faza");
hold on;grid on;
plot(f1,angle(mpxy)*180/pi);legend("CPSD","MY CPSD");
xlabel("f[Hz]");ylabel("theta(°) ");
hold off

figure(16);
plot(w,abs(pxy));title("Ukrsteni spektar-amplituda");
hold on;grid on;
xlim([0 200])
plot(f1,abs(mpxy));legend("CPSD","MY CPSD");
xlabel("f[Hz]");ylabel("|CPSD| ");
hold off

%primetimo da funkcije nisu identične, međutim trend im je, očigledno,
%isti

%% 17.Fazna razlika između izmerenih signala, tokom čitavog merenja
% koristeći CPSD
%///////////////////////////////////////

M=200;
S=100;


delta_phase=[];
Nf=length(frequency);
pi_half=-90*ones(1,Nf/2);

for i=1:Nf
    [out,f_out]=my_cpsd(ch_one(i,:),ch_zero(i,:),hanning(M),S,Nfft,Fs);
    out=angle(out)*180/pi; %posmatramo fazni pomeraj
    index=find_freq_ind(f_out,frequency(i));

    result_i=out(index);
    delta_phase=[delta_phase result_i];
end

figure(17)
subplot(2,1,1);
plot(frequency(1:Nf/2),delta_phase(1:Nf/2));grid on;hold on;
plot(frequency(1:Nf/2),pi_half,'--')
title("Fazni pomeraj do 154s - startovanje turbine");
legend("Fazna razlika","- 90°");
xlabel("f[Hz]");ylabel("theta(°)");

subplot(2,1,2);
plot(frequency(Nf/2:Nf),delta_phase(Nf/2:Nf));grid on;hold on;
set(gca, 'XDir', 'reverse');
plot(frequency(1:Nf/2),pi_half,'--');
legend("Fazna razlika","- 90°");
title("Fazni pomeraj od 152s do 308s - gasenje turbine");
xlabel("f[Hz]");ylabel("theta(°)");

pi_half=-90*ones(1,Nf);

figure(18)
tt=1:1:time;
plot(tt,delta_phase);grid on;hold on;
plot(tt,pi_half,'--');
legend("Fazna razlika","- 90°");
title("Fazni pomeraj tokom vremena");
xlabel("t[s]");ylabel("theta(°)");



%% 18.Praćenje amplitude najizraženijeg harmonika
% način na koji mozemo da rekonstruišemo brzinu obrtanja na osnovu
% spektra vibracionih signala
%///////////////////////////////////////

t_s=1:1:time;
f_hlp=0:Fs/Nfft:Fs/2;
f_out=[];
critical_freq_down=14.64*ones(1,length(t_s));
critical_freq_up=16.6*ones(1,length(t_s));

for i=1:length(t_s)
    x_i=ch_one(i,:);
    X_i=fft(x_i,Nfft)/length(x_i);
    X_i(2:Nfft/2+1)=2*X_i(2:Nfft/2+1);
    X_i=X_i(1:Nfft/2+1);
    [max_value,max_index]=max(abs(X_i));
    f_i=f_hlp(max_index);
    f_out=[f_out f_i];
end
figure(19)
plot(t_s,f_out);grid on;hold on;
xlabel("t[s]");ylabel("Obrt/s");
plot(t_s,critical_freq_down,"r--");hold on;
plot(t_s,frequency);hold on;
plot(t_s,critical_freq_up,"r--");hold on

legend("Amplituda najizraženijeg harmonika","Kritične učestanosti","Merena brzina obrtanja");
title("Prvi harmonik u zavisnosti od vremana");

%% 19.Spektrogram [min Sp. max Sp], [max Sp,min Sp]
%///////////////////////////////////////
figure(20)
spectrogram(y,800,750,1024,Fs);

