function result=my_dft(sample_vec,Ts,nfft)
if nfft<length(sample_vec)
    error("Broj tačaka za DFT nije relevantan");
end

%dodajemo nule kako bi obezbedili nfft tacaka    
add_vec=zeros(1,nfft-length(sample_vec));
sample_vec=[sample_vec add_vec];

N=length(sample_vec);
result=zeros(1,N);

for n=1:N
    for k=1:N
        result(n)=result(n)+sample_vec(k)*exp(-1j*(k-1)*(n-1)*2*pi/N);
    end
end

end

%ne koristi se Ts, ali neka stoji