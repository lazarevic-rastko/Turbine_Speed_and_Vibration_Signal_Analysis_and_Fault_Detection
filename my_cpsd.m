function [cpsd_result,f]=my_cpsd(x,y,w,S,Nfft,fs)
% x - prvi signal
% y - drugi signal
% w - funkcija za prozorovanje, M njena duzina
% S - broj tacaka preklapanja izmedju susednih segmenata
% Nfft - broj tacaka za DFT
% fs - frekvencija odabiranja

if length(x)~=length(y)
    error("signali nisu iste duzine");
end
w=w';
M=length(w);
if M>Nfft
    error("broj tacaka za DFT nije validan");
end

segments_x=[];
segments_y=[];

f=0:fs/Nfft:fs/2;


segments_x = my_buffer(x, M, S);
segments_y=my_buffer(y, M, S);


Kx=size(segments_x);
Ky=size(segments_y);

if Kx~=Ky
    error("Problem tokom izvrsavanja");
end

K=Kx(1);

X_fft=[];
Y_fft=[];

window_energy=sum(w.^2);

for i=1:K
    segments_x(i,:)=segments_x(i,:).*w;
    segments_y(i,:)=segments_y(i,:).*w;
    
    X_row=fft(segments_x(i,:).*w,Nfft)/M;
    Y_row=fft(segments_y(i,:).*w,Nfft)/M;

    segments_x(i,:);
    
    X_fft=[X_fft;X_row];
    Y_fft=[Y_fft;Y_row];
end


Y_fft=conj(Y_fft);
mat_res=X_fft.*Y_fft;

out=zeros(1,Nfft);
for i=1:K
    out=out+mat_res(i,:);
end
out=out/K;

out(2:Nfft/2+1)=2*out(2:Nfft/2+1);
cpsd_result=out(1:Nfft/2+1);
end
