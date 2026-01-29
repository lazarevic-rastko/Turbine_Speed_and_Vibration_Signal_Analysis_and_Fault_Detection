%prva funkcija vrsi pripremu za fft
%i poziva rekurzivnu realizaciju

function result = my_fft(sample_vec, N)

    if mod(log2(N), 1) ~= 0
        error('N mora biti stepen dvojke 2');
    end
    
    len = length(sample_vec);
    
    if len < N
        sample_vec = [sample_vec, zeros(1, N - len)];
    elseif len > N
        error("Broj tačaka za DFT nije relevantan");
    end

    result = fft_recursive(sample_vec);
end

function result = fft_recursive(sample_vec)
    n = length(sample_vec);

    if n == 1
        result = sample_vec;
        return;
    end
    
    % Deljenje vektora na parne i neparne elemente
    a_even = sample_vec(1:2:end);
    a_odd = sample_vec(2:2:end);
    
    % Rekurzivni pozivi za parne i neparne delove
    result_even = fft_recursive(a_even);
    result_odd = fft_recursive(a_odd);
    
    %rotacioni faktor
    wn = exp(-2 * pi * 1j / n); 
    w = 1;
    
    % Kombinovanje rezultata
    result = zeros(1, n);
    for k = 1:n/2
        result(k) = result_even(k) + w * result_odd(k);
        result(k + n/2) = result_even(k) - w * result_odd(k);
        w = w * wn;
    end
end