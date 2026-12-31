function [b,a,n] = Butterworth_Notch()

Fs = 360; % Sampling frequency (Hz)
Fn = Fs/2

Wp = [45 55]; 
Ws = [48 52]; 
Rp=0.5;
Rs=40;
[n,w]=buttord(Wp/Fn,Ws/Fn,Rp,Rs);
disp([n,w]);
[b,a]=butter(n,w,'stop');
figure;
plot_filter(b,a,n,Fs);
sgtitle('Butterworth Notch Filter');
fprintf('Butterworth Notch Filter Order = %d\n', n);

%verify filter
[h ,f]=freqz(b,a,8192,Fs);
 mag_db = 20*log10(abs(h));
 pb = mag_db(f<=45|f>= 55);
 Rp_real=max(pb)-min(pb);
 sb = mag_db(f>=48&f<= 52);
 Rs_real=-max(sb);

 
fprintf('Actual Passband Ripple = %.4f dB\n', Rp_real);
fprintf('Actual Stopband Attenuation = %.4f dB\n', Rs_real);
 
if Rp_real <= 0.5
        disp('Passband: passed');
else
        disp('Passband: failed');
end

if Rs_real >= 40
        disp('Stopband: passed');
else
        disp('Stopband: failed');
end

end