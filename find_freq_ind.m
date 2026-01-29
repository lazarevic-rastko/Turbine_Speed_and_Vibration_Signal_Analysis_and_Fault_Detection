function index=find_freq_ind(data,value)
    %   data  - Vektor u kojem tražimo   vrednost
    %   value - Referentna vrednost
    %   index - Indeks elementa najbližeg zadatoj vrednosti
    
    [~, index] = min(abs(data - value));
end