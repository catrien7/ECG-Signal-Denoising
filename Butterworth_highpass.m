function [b,a,n] = Butterworth_highpass()

Fs = 360; % Sampling frequency (Hz)
Fn= Fs/2;
% Filter specifications

Wp= 0.5;
Ws= 0.1;
Rp=0.5;
Rs=40;
[n,wc]=buttord(Wp/Fn,Ws/Fn,Rp,Rs);
disp([n,wc]);
[b,a]=butter(n,wc,'high');
figure;
plot_filter(b,a,n,Fs);
sgtitle('Butterworth High Pass Filter');
fprintf('Butterworth High-Pass Filter Order = %d\n', n);

%verify filter
[h,f]=freqz(b,a,8192,Fs);   %calculating actual Rp,Rs
 mag_db = 20*log10(abs(h));
 pb=mag_db(f>=0.5);
 Rp_real=max(pb)-min(pb);
 sb=mag_db(f<=0.1);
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