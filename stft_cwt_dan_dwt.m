% STFT, CWT and 4-level DWT (db4) of the noisy ECG
load ecg_noisy_2dB.mat                                  % ecg_noisy, t, fs
fs = double(fs);   

figure, spectrogram(ecg_noisy, hann(64), 60, 64, fs, 'yaxis'), title('STFT') % Coding STFT hanya satu baris

figure, cwt(ecg_noisy, fs) % Coding CWT hanya satu baris

[c,l] = wavedec(ecg_noisy, 4, 'db4');                   % Coding DWT tiga baris
r = @(ty,k) reshape(wrcoef(ty,c,l,'db4',k), [], 1);     % rebuild one band
figure; stackedplot(t, [ecg_noisy r('a',4) r('d',4) r('d',3) r('d',2) r('d',1)], ...
    'DisplayLabels', {'Noisy','A4','D4','D3','D2','D1'}) 
