function result=speech_lab_selftest()
% Run all 29 methods on reproducible synthetic stereo WAV and check identities.
% This is not a speech accuracy benchmark. It also checks mono ICA separately.
folder=fullfile(pwd,['SpeechLab_SelfTest_' datestr(now,'yyyymmdd_HHMMSSFFF')]);mkdir(folder);
fs=16000;t=(0:fs-1)'/fs;s1=.30*sin(2*pi*200*t)+.10*sin(2*pi*400*t);s2=.20*sin(2*pi*731*t).*(.6+.4*sin(2*pi*3*t));
a=[s1+.6*s2,.4*s1-s2];wav=fullfile(folder,'synthetic_stereo.wav');audiowrite(wav,a,fs,'BitsPerSample',24);
c=struct('durationSec',1,'tfChannels',32,'maxTfColumns',300,'waveletLevel',3,'ssaSec',.25,'ssaWindow',64,'emdSec',.25,'pcaRank',5);
result=speech_lab_engine(wav,speech_lab_catalog(),c,fullfile(folder,'all_methods'));
R=result.results; checks={};
checks(end+1,:)={'All 29 methods computed',sum(strcmp(result.status.Status,'OK'))==29};
checks(end+1,:)={'All individual and comparison figures exported',size(result.figures,1)==35};
try,checks(end+1,:)={'DFT equals FFT',norm(R.DFT.extra.complex-R.FFT.extra.complex)/max(norm(R.FFT.extra.complex),eps)<1e-10};catch,checks(end+1,:)={'DFT equals FFT',false};end
try,checks(end+1,:)={'PSD Parseval consistency',abs(R.PSD.metrics{1,2}-R.PSD.metrics{2,2})<1e-10};catch,checks(end+1,:)={'PSD Parseval consistency',false};end
for name={'DWT','WPT'},nm=name{1};try,checks(end+1,:)={[nm ' reconstruction'],R.(nm).metrics{1,2}<1e-10};catch,checks(end+1,:)={[nm ' reconstruction'],false};end,end
try,checks(end+1,:)={'DCT Parseval',R.DCT.metrics{2,2}<1e-10};catch,checks(end+1,:)={'DCT Parseval',false};end
try,checks(end+1,:)={'EMD full reconstruction',R.EMD.metrics{2,2}<1e-10};catch,checks(end+1,:)={'EMD full reconstruction',false};end
try,checks(end+1,:)={'PCA and KLT eigenvalues',norm(double(R.PCA.z)-double(R.KLT.z))/max(norm(double(R.KLT.z)),eps)<1e-5};catch,checks(end+1,:)={'PCA and KLT eigenvalues',false};end
mono=fullfile(folder,'synthetic_mono.wav');audiowrite(mono,s1+s2,fs,'BitsPerSample',24);m=speech_lab_engine(mono,{'ICA'},c,fullfile(folder,'mono_ica'));
checks(end+1,:)={'Mono ICA labeled as exploratory',isfield(m.results,'ICA')&&contains(m.results.ICA.note,'NOT physical speaker separation')};
T=cell2table(checks,'VariableNames',{'Test','Pass'});writetable(T,fullfile(folder,'selftest_checks.csv'));disp(T);fprintf('Self-test folder: %s\n',folder);
if ~all(T.Pass),warning('One or more checks failed. Share selftest_checks.csv and diagnostics.');end
end
