function plot_interval(x_axs,y_axs,start_time,end_time)

if length(x_axs)~=length(y_axs)
    error("Ulazni vektori nisu jednakih duzina")
end
if start_time>end_time
    error("Nevazeci interval!")
end

start_ind=1;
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

plot(x_axs(start_ind:end_ind),y_axs(start_ind:end_ind));grid on;
title("Siganal na segmentu ["+string(start_time)+","+string(end_time)+"]s");ylabel("x(t)");xlabel("t[s]");
xlabel("t[s]");ylabel("d [µm]");
end
              





