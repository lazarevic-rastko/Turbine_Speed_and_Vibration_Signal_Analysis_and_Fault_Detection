function result=my_dft_one(sample_vec,Ts,nfft)
if nfft<length(sample_vec)
    error("Broj tačaka za DFT nije relevantan");
end
%dodajemo nule kako bi obezbedili nfft tacaka    
add_vec=zeros(1,nfft-length(sample_vec));

sample_vec=[sample_vec add_vec];

N=length(sample_vec);

result=sample_vec*dftmtx(N);

end

%ne koristi se Ts, ali neka stoji