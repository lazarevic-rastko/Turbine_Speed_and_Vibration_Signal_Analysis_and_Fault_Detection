function out=prepare_fft_interval(x_axs,y_axs,start_time,end_time)
if start_time>end_time
    error("Nevazeci interval!")
end

start_ind=1;
length(x_axs);
end_ind=length(x_axs);
max_ind=length(x_axs);

for i=1:max_ind
    if x_axs(i)>=start_time
        start_ind=i;
        break;
    end
end

for i=1:max_ind
    if x_axs(i)>=end_time
        end_ind=i;
        break;
    end
end

out=y_axs(start_ind:end_ind-1);
end