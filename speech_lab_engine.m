function out = speech_lab_engine(wav, methods, cfg, outdir, progress)
% Speech Analysis Lab v1.0. MATLAB R2025b target. No required extra toolbox.
% out = speech_lab_engine('file.wav', {'STE','STFT'}, struct(), 'results');
% See README for conventions, limitations and interpretation.
if nargin<2 || isempty(methods), methods=speech_lab_catalog(); end
if nargin<3 || isempty(cfg), cfg=struct(); end
if nargin<4 || isempty(outdir), outdir=fullfile(pwd,['SpeechLab_' datestr(now,'yyyymmdd_HHMMSSFFF')]); end
if nargin<5, progress=@(s) fprintf('%s\n',s); end
cfg=defaults(cfg); [catalog,groups,groupNames]=speech_lab_catalog();
methods=cellstr(string(methods)); methods=methods(:)';
assert(all(ismember(methods,catalog)), 'Unknown method name.');
methods=catalog(ismember(catalog,methods));
if ~exist(outdir,'dir'), mkdir(outdir); end
[ok,attr]=fileattrib(outdir); assert(ok,'Cannot resolve output folder.'); outdir=attr.Name;
logfile=fullfile(outdir,'diagnostics.txt'); fid=fopen(logfile,'w','n','UTF-8'); assert(fid>0,'Cannot open diagnostics.');
cleanup=onCleanup(@() fclose(fid)); %#ok<NASGU>
fprintf(fid,'Speech Analysis Lab v1.0\nMATLAB: %s\nPlatform: %s\n',version,computer);
fprintf(fid,'Toolboxes:\n%s\n',evalc('ver'));
info=audioinfo(wav); fs0=info.SampleRate;
first=1+round(cfg.startSec*fs0); assert(first<=info.TotalSamples,'Start is outside WAV.');
last=min(info.TotalSamples,first+max(1,round(cfg.durationSec*fs0))-1);
[a,fs]=audioread(wav,[first last]); assert(all(isfinite(a(:))),'Nonfinite audio samples.');
assert(size(a,1)>=32,'Select at least 32 samples.');
raw=a; if cfg.targetFs>0 && fs>cfg.targetFs
    if exist('resample','file')==2
        try, [p,q]=rat(cfg.targetFs/fs,1e-10); a=resample(a,p,q); fs=cfg.targetFs;
        catch ME, fprintf(fid,'resample failed; base fallback: %s\n',ME.message); a=base_resample(a,fs,cfg.targetFs); fs=cfg.targetFs; end
    else
        fprintf(fid,'resample unavailable; windowed-sinc anti-alias + linear interpolation fallback.\n'); a=base_resample(a,fs,cfg.targetFs); fs=cfg.targetFs;
    end
end
assert(size(a,1)>=32,'Too few samples after resampling.');
a=a-mean(a,1); x=mean(a,2); channelMode='mean of DC-removed channels';
if norm(x)<1e-8*max(norm(a,'fro'),eps) && norm(a,'fro')>0, x=a(:,1); channelMode='first channel (mean cancelled)'; end
N=numel(x); assert(N<=960000,'Analysis segment exceeds 960000 samples. Reduce duration or target sample rate.'); t=(0:N-1)'/fs; offset=(first-1)/fs0;
L=min(N,max(16,round(cfg.frameMs*fs/1000))); H=max(1,round(cfg.hopMs*fs/1000)); H=min(H,L);
starts=1:H:(N-L+1); assert(numel(starts)*L<=12000000,'Too many frame samples; increase hop or shorten segment.'); F=x((0:L-1)'+starts); tc=offset+(starts-1+(L-1)/2)/fs;
w=.54-.46*cos(2*pi*(0:L-1)'/max(1,L-1)); nfft=2^nextpow2(L); if mod(nfft,2), nfft=nfft+1; end
X=fft(F.*w,nfft,1); nf=nfft/2+1; X=X(1:nf,:); f=(0:nf-1)'*fs/nfft;
P=abs(X).^2/(fs*sum(w.^2)); if nf>2, P(2:end-1,:)=2*P(2:end-1,:); end
% Precomputed shared frame features; same observations for SVD/PCA/KLT.
mel=filterbank(f,26,'mel'); lm=log(max(mel*P*(fs/nfft),1e-12));
bark=filterbank(f,19,'bark'); pb=max(bark*P*(fs/nfft),1e-12);
B=struct('x',x,'a',a,'fs',fs,'N',N,'t',t+offset,'offset',offset,'F',F,'L',L,'H',H,'tc',tc,'w',w,'X',X,'P',P,'f',f,'nfft',nfft,'lm',lm,'pb',pb,'bark',bark,'cfg',cfg);
meta=struct('file',char(wav),'originalFs',fs0,'analysisFs',fs,'channels',size(a,2),'offsetSec',offset,'durationSec',N/fs,'originalDurationSec',info.Duration,'frameSamples',L,'hopSamples',H,'frames',numel(starts),'channelMode',channelMode,'clipFraction',mean(abs(raw(:))>=.999),'config',cfg);
fprintf(fid,'\nMetadata: %s\n',jsonencode(meta));
progress(sprintf('Loaded %.3f s at %g Hz; %d frames.',N/fs,fs,numel(starts)));
R=struct(); status=cell(0,5); metrics=cell(0,4); files=cell(0,2);
% Overview always exported.
fig=figure('Visible','off','Color','w','Position',[100 100 1100 420]); ax=axes(fig); plot(ax,B.t,x); grid(ax,'on'); xlabel(ax,'Time (s)'); ylabel(ax,'Amplitude'); title(ax,'Analysis segment (DC removed)');
exportfig(fig,fullfile(outdir,'00_Waveform.png')); close(fig); files(end+1,:)={'Waveform','00_Waveform.png'};
for i=1:numel(methods)
    name=methods{i}; g=groups(strcmp(catalog,name)); progress(sprintf('[%d/%d] %s',i,numel(methods),name)); tic;
    try
        r=compute(name,B); elapsed=toc; r.elapsed=elapsed;
        R.(name)=r; % preserve computation even if visualization fails
        for k=1:size(r.metrics,1), metrics(end+1,:)={name,r.metrics{k,1},r.metrics{k,2},r.metrics{k,3}}; end %#ok<AGROW>
        status(end+1,:)={name,groupNames{g},'OK',elapsed,r.note}; %#ok<AGROW>
        fprintf(fid,'OK %s %.4f s | %s\n',name,elapsed,r.note);
        try
            fn=sprintf('%02d_%s.png',g,name); fig=figure('Visible','off','Color','w','Position',[100 100 1100 640]); drawresult(fig,r); exportfig(fig,fullfile(outdir,fn)); close(fig); files(end+1,:)={name,fn}; %#ok<AGROW>
            if strcmp(r.kind,'line') && numel(r.x)<=100000 && size(r.z,1)==numel(r.x)
                writematrix([r.x(:),double(r.z)],fullfile(outdir,[name '_curves.csv']));
            end
        catch ME, fprintf(fid,'Plot/export warning %s: %s\n',name,ME.message); if exist('fig','var') && isgraphics(fig),close(fig);end
        end
    catch ME
        elapsed=toc; status(end+1,:)={name,groupNames{g},'ERROR',elapsed,ME.message}; %#ok<AGROW>
        fprintf(fid,'ERROR %s: %s\n',name,getReport(ME,'extended','hyperlinks','off')); progress(['ERROR ' name ': ' ME.message]);
    end
end
% Scientifically meaningful, group-specific comparisons.
try
    [cmp,cf]=comparisons(R,B,outdir); files=[files;cf];
catch ME
    cmp={'Comparison','ERROR',NaN,ME.message}; fprintf(fid,'Comparison error: %s\n',getReport(ME,'extended','hyperlinks','off'));
end
if isempty(metrics),metrics={'General','No computed metrics',NaN,'n/a'};end
T=cell2table(status,'VariableNames',{'Method','Group','Status','Seconds','Notes'});
Q=cell2table(metrics,'VariableNames',{'Method','Metric','Value','Unit'});
C=cell2table(cmp,'VariableNames',{'Group','Metric','Value','Interpretation'});
writetable(T,fullfile(outdir,'method_status.csv')); writetable(Q,fullfile(outdir,'metrics.csv')); writetable(C,fullfile(outdir,'comparisons.csv'));
out=struct('metadata',meta,'results',R,'status',T,'metrics',Q,'comparisons',C,'figures',{files},'folder',outdir);
% Save raw selected mono segment and actual algorithm output, not entire original file.
save(fullfile(outdir,'analysis_results.mat'),'out','x','fs','-v7.3');
write_report(out,fullfile(outdir,'report.html'));
% Small share bundle: plots, CSVs, report, diagnostics and metadata. MAT kept separately.
fidmeta=fopen(fullfile(outdir,'metadata.json'),'w','n','UTF-8'); fprintf(fidmeta,'%s',jsonencode(meta,'PrettyPrint',true)); fclose(fidmeta);
fprintf(fid,'Completed: %d / %d methods OK.\n',sum(strcmp(T.Status,'OK')),height(T));
clear cleanup; % flush log before zip
try
    ds=[dir(fullfile(outdir,'*.png'));dir(fullfile(outdir,'*.csv'));dir(fullfile(outdir,'*.html'));dir(fullfile(outdir,'*.txt'));dir(fullfile(outdir,'*.json'))];
    zip(fullfile(outdir,'review_bundle.zip'),{ds.name},outdir);
catch ME, progress(['ZIP warning: ' ME.message]); end
progress(sprintf('Done: %d/%d. %s',sum(strcmp(T.Status,'OK')),height(T),outdir));
end

function y=base_resample(a,fs,ft)
% Anti-alias before downsampling. Reflection-pad to reduce edge transients.
ratio=ft/fs; half=min(2048,max(32,ceil(16/ratio))); k=(-half:half)'; fc=.45*ratio; h=2*fc*ones(size(k)); nz=k~=0;h(nz)=sin(2*pi*fc*k(nz))./(pi*k(nz));h=h.*(.5+.5*cos(pi*k/half));h=h/sum(h);
N=size(a,1); q=min(half,N-1); pad=[flipud(a(2:q+1,:));a;flipud(a(end-q:end-1,:))];v=conv2(pad,h,'same');v=v(q+1:q+N,:); t=(0:floor((N-1)*ratio))'/ratio+1; y=interp1((1:N)',v,t,'linear');
end
function c=defaults(c)
d=struct('startSec',0,'durationSec',10,'targetFs',16000,'frameMs',25,'hopMs',10,'f0min',70,'f0max',400,'tfChannels',96,'maxTfColumns',1500,'waveletLevel',4,'lpcOrder',12,'mfccCount',13,'gstG',2,'gstL',0.5,'cqtB',12,'sffPole',.98,'ssaSec',.75,'ssaWindow',128,'ssaRank',8,'emdSec',1,'emdMaxIMF',6,'pcaRank',10,'icaLags',6,'seed',42);
fn=fieldnames(d); for i=1:numel(fn), if ~isfield(c,fn{i}),c.(fn{i})=d.(fn{i});end,end
assert(isfinite(c.startSec)&&c.startSec>=0&&isfinite(c.durationSec)&&c.durationSec>0&&c.durationSec<=30,'Duration must be >0 and <=30 s.');
assert(c.frameMs>=5&&c.frameMs<=100&&c.hopMs>0&&c.hopMs<=c.frameMs,'Invalid frame/hop.');
assert(c.targetFs==0||(c.targetFs>=4000&&c.targetFs<=48000&&c.targetFs==round(c.targetFs)),'Invalid target sample rate.');
assert(c.tfChannels>=8&&c.tfChannels<=256&&c.maxTfColumns>=50&&c.maxTfColumns<=5000,'Invalid TF limits.');
assert(c.f0min>0&&c.f0max>c.f0min&&c.gstG>0&&c.gstL>0&&c.sffPole>0&&c.sffPole<1,'Invalid frequency parameters.');
assert(c.waveletLevel>=1&&c.waveletLevel<=8&&c.lpcOrder>=1&&c.mfccCount>=1&&c.mfccCount<=26&&c.cqtB>=2&&c.cqtB<=24,'Invalid method parameters.');
assert(c.ssaSec>0&&c.ssaSec<=2&&c.ssaWindow>=2&&c.ssaWindow<=512&&c.ssaRank>=1&&c.emdSec>0&&c.emdSec<=5&&c.emdMaxIMF>=1&&c.emdMaxIMF<=12&&c.pcaRank>=1&&c.icaLags>=2&&c.icaLags<=16,'Invalid decomposition parameters.');
ints={'tfChannels','maxTfColumns','waveletLevel','lpcOrder','mfccCount','cqtB','ssaWindow','ssaRank','emdMaxIMF','pcaRank','icaLags'}; for k=1:numel(ints), assert(c.(ints{k})==round(c.(ints{k})),'Integer parameter required.');end
end
function r=make(name,kind,x,y,z,note,met)
r=struct('name',name,'kind',kind,'x',x(:),'y',y(:),'z',single(z),'note',note,'metrics',{met},'xlabel','Time (s)','ylabel','Amplitude','labels',{{}},'extra',struct());
end
function r=compute(name,b)
x=b.x; fs=b.fs; c=b.cfg; F=b.F; N=b.N; L=b.L; tc=b.tc;
switch name
case 'STE'
    e=sum(F.^2,1)'; r=make(name,'line',tc,[],[e,e/L,sqrt(e/L)],'Rectangular frames; raw energy, mean square and RMS.',{'Mean RMS',mean(sqrt(e/L)),'amplitude'}); r.labels={'STE','Mean square','RMS'};
case 'ZCR'
    z=sum(diff(F>=0,1,1)~=0,1)'/(L-1); r=make(name,'line',tc,[],z,'Crossings / (L-1); zero treated as nonnegative.',{'Mean ZCR',mean(z),'fraction'});
case {'ACF','AMDF'}
    [lag,V,pitch,conf]=pitchtrack(F,fs,c,name); r=make(name,'line',tc,[],pitch,'Candidate F0 (NaN for low confidence); thresholds are heuristic, not validated voicing.',{'Median candidate F0',medfinite(pitch),'Hz';'Candidate coverage',mean(isfinite(pitch))*100,'%'}); r.ylabel='F0 (Hz)'; r.extra=struct('lag',lag,'map',single(V),'confidence',conf,'frameTime',tc);
case 'TEO'
    q=zeros(N,1); q(2:end-1)=x(2:end-1).^2-x(1:end-2).*x(3:end); ix=(0:L-1)'+(1:b.H:(N-L+1)); z=mean(q(ix),1)'; r=make(name,'line',tc,[],z,'Signed three-sample Teager operator; endpoints set to zero; not physical energy.',{'Negative interior fraction',mean(q(2:end-1)<0)*100,'%'}); r.extra.sampleTEO=single(q);
case {'FT','DFT','FFT'}
    % Matched rectangular excerpt for direct DFT, FFT and numerical FT.
    n=min(256,N); seg=x(1:n); nn=(0:n-1)'; k=(0:floor(n/2))'; ff=k*fs/n;
    if strcmp(name,'DFT'), z=exp(-2i*pi/n*(k*nn'))*seg; note='Direct DFT of first <=256 samples; rectangular window; nonnegative-frequency subset of unscaled DFT coefficients.';
    elseif strcmp(name,'FFT'), tmp=fft(seg); z=tmp(k+1); note='FFT of identical <=256-sample excerpt; full segment FFT additionally stored in extra.';
    else
        ff=linspace(0,fs/2,4*n+1)'; z=exp(-2i*pi*(ff*(nn'/fs)))*seg/fs; note='Numerical FT approximation: rectangular Riemann sum on same excerpt; units amplitude*s; not continuous exact FT.';
    end
    r=make(name,'line',ff,[],abs(z),note,{'Peak frequency',ff(find(abs(z)==max(abs(z)),1)),'Hz'}); r.xlabel='Frequency (Hz)'; r.ylabel='Magnitude'; r.extra.complex=z; r.extra.excerptSamples=n;
    if strcmp(name,'FFT'), a=fft(x); jj=1:floor(N/2)+1; r.extra.fullFrequency=(jj-1)'*fs/N; r.extra.fullComplex=single(a(jj)); end
case 'DCT'
    n=min(512,N); seg=x(1:n); z=dctmat(n,n)*seg; total=sum(z.^2); q=min(32,n); r=make(name,'line',(0:n-1)',[],z,'Orthonormal DCT-II of first <=512 samples.',{'First 32 coefficient energy',100*sum(z(1:q).^2)/max(total,eps),'%';'Parseval absolute error',abs(total-sum(seg.^2)),'amplitude^2'}); r.xlabel='Coefficient index';
case 'PSD'
    % Welch 25 ms Hamming, same STFT power normalization, average over frames.
    z=mean(b.P,2); p=sum(z)*fs/b.nfft; r=make(name,'line',b.f,[],10*log10(max(z,1e-20)),'Welch-like average of one-sided Hamming periodograms, configured overlap.',{'Integrated PSD',p,'amplitude^2';'Window-weighted mean square',mean(sum((F.*b.w).^2,1)/sum(b.w.^2)),'amplitude^2'}); r.xlabel='Frequency (Hz)'; r.ylabel='PSD (dB/Hz)'; r.extra.linear=z;
case 'STFT'
    [j,~]=sampleidx(numel(tc),c.maxTfColumns); r=make(name,'tf',tc(j),b.f,b.X(:,j),'Hamming window, complex FFT; grid spacing is not effective resolution.',{'FFT bin spacing',fs/b.nfft,'Hz';'Frame hop',b.H/fs*1000,'ms'}); r.extra.fullFrames=numel(tc);
case {'CWT','CQT','ST','GST','SFF'}
    r=tfmethod(name,b);
case {'DWT','WPT'}
    r=haarbank(name,b);
case {'MFCC','LPC','LPCC','PLP','RASTA'}
    r=cepstral(name,b);
case {'SVD','PCA','KLT'}
    r=linear_subspace(name,b);
case 'SSA'
    r=ssa_method(b);
case 'ICA'
    r=ica_method(b);
case 'EMD'
    r=emd_method(b);
otherwise, error('Unknown method');
end
end
function [lag,V,pitch,conf]=pitchtrack(F,fs,c,name)
L=size(F,1); M=size(F,2); lo=max(1,ceil(fs/c.f0max)); hi=min(L-2,floor(fs/c.f0min)); assert(hi>lo,'Frame too short for requested F0 range.'); lag=lo:hi; V=zeros(numel(lag),M); F=F-mean(F,1);
for i=1:numel(lag)
    k=lag(i); A=F(1:end-k,:); B=F(k+1:end,:);
    if strcmp(name,'ACF'), V(i,:)=sum(A.*B,1)./max(sqrt(sum(A.^2,1).*sum(B.^2,1)),eps);
    else, V(i,:)=mean(abs(A-B),1)./max(mean(abs(A),1)+mean(abs(B),1),eps); end
end
pitch=nan(M,1); conf=nan(M,1); en=sqrt(mean(F.^2,1)); gate=max(1e-8,.03*max(en));
for m=1:M
    if en(m)<gate,continue,end
    v=V(:,m); if strcmp(name,'AMDF'), v=1-v; end
    pk=find(v(2:end-1)>=v(1:end-2)&v(2:end-1)>=v(3:end))+1; if isempty(pk),continue,end
    best=max(v(pk)); threshold=.85*best; i=pk(find(v(pk)>=threshold,1)); conf(m)=v(i);
    if v(i)<.55,continue,end
    den=v(i-1)-2*v(i)+v(i+1); delta=0; if abs(den)>eps,delta=.5*(v(i-1)-v(i+1))/den;end
    pitch(m)=fs/(lag(i)+max(-.5,min(.5,delta)));
end
end
function [j,step]=sampleidx(n,maxcols)
step=max(1,ceil(n/maxcols)); j=1:step:n;
end
function y=medfinite(x)
x=x(isfinite(x)); if isempty(x),y=NaN;else,y=median(x);end
end
function D=dctmat(k,n)
D=sqrt(2/n)*cos(pi/n*((0:k-1)'*((0:n-1)+.5))); D(1,:)=D(1,:)/sqrt(2);
end
function B=filterbank(f,m,mode)
if strcmp(mode,'mel'), map=@(v)2595*log10(1+v/700); invmap=@(v)700*(10.^(v/2595)-1); else,map=@(v)6*asinh(v/600);invmap=@(v)600*sinh(v/6);end
edges=invmap(linspace(map(0),map(f(end)),m+2)); B=zeros(m,numel(f));
for i=1:m, B(i,:)=max(0,min((f-edges(i))/(edges(i+1)-edges(i)),(edges(i+2)-f)/(edges(i+2)-edges(i+1))))'; end
end
function r=tfmethod(name,b)
x=b.x; fs=b.fs; N=b.N; c=b.cfg; [j,step]=sampleidx(N,c.maxTfColumns); tt=b.t(j); n=(0:N-1)';
% Each frequency processed separately to bound memory. Sampled output grid.
fmin=max(40,2*fs/N); fmax=.48*fs;
assert(fmax>fmin,'Segment too short for TF frequency range.');
if strcmp(name,'CQT')
    f=fmin*2.^((0:floor(c.cqtB*log2(fmax/fmin)))/c.cqtB); Q=1/(2^(1/c.cqtB)-1);
elseif strcmp(name,'CWT')
    f=logspace(log10(fmin),log10(fmax),c.tfChannels);
elseif any(strcmp(name,{'ST','GST'}))
    % Exact DFT-bin centers, zero frequency separately.
    bins=unique(round(linspace(0,floor(N/2),c.tfChannels))); f=bins*fs/N;
else
    f=linspace(fmin,fmax,c.tfChannels);
end
z=complex(zeros(numel(f),numel(j),'single')); extra=struct();
switch name
case {'ST','GST'}
    X=fft(x); eta=[0:ceil(N/2)-1,-floor(N/2):-1]'*fs/N;
    for k=1:numel(f)
        if bins(k)==0, z(k,:)=mean(x);continue,end
        g=1; if strcmp(name,'GST'),g=c.gstG;end
        w=exp(-2*pi^2*(eta/(g*f(k))).^2);
        if strcmp(name,'GST'),w=w.*(abs(eta)<=c.gstL*f(k));end
        y=ifft(X(mod((0:N-1)'+bins(k),N)+1).*w); z(k,:)=single(y(j)).';
    end
    note='Frequency-domain Stockwell; periodic boundary convention; sampled DFT-bin rows and time columns, not a fully invertible grid.';
    if strcmp(name,'GST'),note=sprintf('%s GST G=%g, L=%g (Gaussian + ideal baseband low-pass).',note,c.gstG,c.gstL);end
case 'SFF'
    d=[0;diff(x)];
    for k=1:numel(f)
        shifted=d.*exp(1i*(pi-2*pi*f(k)/fs)*n);
        y=filter(1,[1 c.sffPole],shifted); z(k,:)=single(y(j)).';
    end
    note=sprintf('Differencing + modulation to Nyquist + negative-real-pole resonator r=%g; sample-wise filtering, saved time columns decimated.',c.sffPole);
case 'CQT'
    lens=zeros(size(f));
    for k=1:numel(f)
        len=max(3,ceil(Q*fs/f(k))); len=2*floor(len/2)+1; lens(k)=len; m=(-(len-1)/2:(len-1)/2)';
        w=.5+.5*cos(2*pi*m/max(1,len-1)); h=w.*exp(2i*pi*f(k)*m/fs)/max(sum(w),eps);
        y=fftconv_same(x,h); z(k,:)=single(y(j)).';
    end
    extra.windowSamples=lens; extra.Q=Q; note=sprintf('Explicit constant-Q Hann kernels; B=%d bins/octave; zero-padded boundaries, complex coefficients; not inverse-CQT.',c.cqtB);
case 'CWT'
    % Analytic-ish Morlet kernel, w0=6, L1 normalization. Finite support.
    w0=6; scales=w0*fs./(2*pi*f); extra.scalesSamples=scales;
    for k=1:numel(f)
        s=scales(k); m=(-ceil(4*s):ceil(4*s))'; u=m/s;
        h=(exp(1i*w0*u)-exp(-w0^2/2)).*exp(-u.^2/2); h=h/max(sum(abs(h)),eps);
        y=fftconv_same(x,h); z(k,:)=single(y(j)).';
    end
    extra.edgeSeconds=4*scales/fs; note='Sampled CWT, complex Morlet w0=6, finite +/-4 scale support, L1 normalization; zero-padded edges. Not MATLAB cwt normalization by default.';
end
r=make(name,'tf',tt,f,z,note,{'Saved frequency rows',numel(f),'count';'Saved time step',step/fs*1000,'ms'}); r.extra=extra; r.extra.computedSampleRate=fs; r.extra.savedTimeStride=step;
end
function y=fftconv_same(x,h)
N=numel(x); L=numel(h); nfft=2^nextpow2(N+L-1); v=ifft(fft(x,nfft).*fft(h,nfft)); start=floor(L/2)+1; y=v(start:start+N-1);
end
function r=haarbank(name,b)
x=b.x; N=b.N; fs=b.fs; J=min(b.cfg.waveletLevel,floor(log2(N))); p=2^J; M=ceil(N/p)*p; xp=[x;zeros(M-N,1)];
[j,~]=sampleidx(N,b.cfg.maxTfColumns);
if strcmp(name,'DWT')
    a=xp; ds=cell(J,1); bands=zeros(J+1,2);
    for l=1:J, [a,ds{l}]=split_haar(a); bands(l,:)=[fs/2^(l+1),fs/2^l]; end
    coeff=[{a};flipud(ds)]; bands=[0 fs/2^(J+1);flipud(bands(1:J,:))];
    rec=a; for l=J:-1:1, rec=join_haar(rec,ds{l});end
    % DWT approximated subband contributions at original sample rate.
    z=zeros(numel(j),J+1,'single'); q=a; for l=J:-1:1,q=join_haar(q,zeros(size(q)));end; z(:,1)=single(q(j));
    for k=1:J
        level=J-k+1; q=join_haar(zeros(size(ds{level})),ds{level});
        for l=level-1:-1:1,q=join_haar(q,zeros(size(q)));end; z(:,k+1)=single(q(j));
    end
else
    nodes={xp};
    for l=1:J
        new=cell(2*numel(nodes),1); for k=1:numel(nodes),[new{2*k-1},new{2*k}]=split_haar(nodes{k});end;nodes=new;
    end
    % Gray-code frequency order for critically sampled Haar packets.
    order=double(bitxor(uint32(0:p-1),bitshift(uint32(0:p-1),-1)))+1;
    coeff=nodes(order); bands=[(0:p-1)' (1:p)']*fs/(2*p); rec=packet_inverse(nodes); z=zeros(numel(j),p,'single');
    for k=1:p
        q=cellfun(@(v)zeros(size(v)),nodes,'UniformOutput',false); q{order(k)}=nodes{order(k)}; tmp=packet_inverse(q); z(:,k)=single(tmp(j));
    end
end
energy=cellfun(@(v)sum(v.^2),coeff); normErr=norm(rec(1:N)-x)/max(norm(x),eps);
r=make(name,'bands',(1:numel(coeff))',[],energy(:)/max(sum(energy),eps)*100,sprintf('Orthonormal Haar; level %d; zero padding %d samples; nominal bands (not ideal brick-wall).',J,M-N),{'Reconstruction relative error',normErr,'ratio';'Coefficient energy error',abs(sum(energy)-sum(xp.^2))/max(sum(xp.^2),eps),'ratio';'Terminal bands',numel(coeff),'count'});
r.xlabel='Frequency-ordered terminal band'; r.ylabel='Energy share (%)'; r.extra=struct('coefficients',{coeff},'bandsHz',bands,'reconstructed',single(rec(1:N)),'subbandTime',b.t(j),'subbandWaveforms',z,'level',J);
end
function [a,d]=split_haar(x), a=(x(1:2:end)+x(2:2:end))/sqrt(2); d=(x(1:2:end)-x(2:2:end))/sqrt(2); end
function x=join_haar(a,d), x=zeros(2*numel(a),1); x(1:2:end)=(a+d)/sqrt(2); x(2:2:end)=(a-d)/sqrt(2); end
function x=packet_inverse(nodes)
while numel(nodes)>1, q=cell(numel(nodes)/2,1); for i=1:numel(q),q{i}=join_haar(nodes{2*i-1},nodes{2*i});end;nodes=q;end;x=nodes{1};
end
function r=cepstral(name,b)
c=b.cfg; M=numel(b.tc); p=min([c.lpcOrder,b.L-2,18]); extra=struct();
switch name
case 'MFCC'
    z=dctmat(c.mfccCount,size(b.lm,1))*b.lm; note='26 triangular Mel filters, log energies, orthonormal DCT-II including c0; no pre-emphasis.'; extra.logMel=single(b.lm); extra.delta=single(regdelta(z)); extra.delta2=single(regdelta(double(extra.delta)));
case {'LPC','LPCC'}
    a=zeros(p,M); err=zeros(1,M);
    for i=1:M
        v=b.F(:,i).*b.w; ac=zeros(p+1,1); for k=0:p,ac(k+1)=v(1:end-k)'*v(1+k:end);end
        [a(:,i),err(i)]=lpc_ac(ac,p);
    end
    if strcmp(name,'LPC'),z=a;note='Autocorrelation LPC with small diagonal regularization; predictor sign convention A(z)=1-sum(a_k*z^-k); root-based formants are candidates only.';
    else,z=lpcc(a,err,c.mfccCount);note='LPCC from identical LPC; c0=log(sqrt(prediction-error energy)); positive predictor convention.';end
    extra.predictor=a; extra.errorEnergy=err;
    if strcmp(name,'LPC')
        den=1-exp(-2i*pi*(b.f/b.fs)*(1:p))*a; extra.envelopeDb=single(10*log10(max((err/b.L)./max(abs(den).^2,1e-12),1e-20))); extra.frequency=b.f;
        formants=nan(3,M); for k=1:M, rt=roots([1;-a(:,k)]); hz=angle(rt)*b.fs/(2*pi); bw=-b.fs/pi*log(max(abs(rt),eps)); ok=hz>=90&hz<=min(5000,.49*b.fs)&bw>0&bw<500; v=sort(hz(ok)); q=min(3,numel(v)); formants(1:q,k)=v(1:q);end; extra.formantsHz=single(formants);
    end
case 'PLP'
    % Bark critical-band approximation using triangular weights; standard equal-loudness formula.
    f=b.f; centers=sum(b.bark.*f',2)./max(sum(b.bark,2),eps); fcHz=centers; % equal-loudness formula uses Hz, not rad/s
    E=(fcHz.^2./(fcHz.^2+1.6e5)).^2.*(fcHz.^2+1.44e6)./(fcHz.^2+9.61e6);
    aud=(b.pb.*E).^(1/3); a=zeros(p,M); err=zeros(1,M);
    % IDFT of symmetric auditory-band sequence (uniform Bark-index grid).
    for i=1:M
        v=aud(:,i); ac=real(ifft([v;v(end-1:-1:2)])); [a(:,i),err(i)]=lpc_ac(ac(1:p+1),p);
    end
    z=lpcc(a,err,c.mfccCount); extra.auditory=single(aud); extra.predictor=a;
    note='Educational PLP variant: 19 triangular Bark bands, equal-loudness (Hz), cube root, symmetric auditory-index IDFT, LPC and cepstra; not bit-identical Hermansky/HTK.';
case 'RASTA'
    u=log(b.pb); z=zeros(size(u));
    % Initialize four past values with first frame to suppress artificial startup step.
    for k=1:size(u,1), tmp=filter([.2 .1 0 -.1 -.2],[1 -.94],[repmat(u(k,1),1,4),u(k,:)]); z(k,:)=tmp(5:end)-.94.^(0:M-1)*tmp(4)*.94;end
    note='RASTA temporal IIR on 19 log-Bark energy trajectories; initial constant-history compensation; not full RASTA-PLP.'; extra.before=single(u);
end
r=make(name,'feature',b.tc,(1:size(z,1))',z,note,{'Feature dimension',size(z,1),'count';'Mean within-feature SD',mean(std(z,0,2)),'native units'}); r.extra=extra;
end
function d=regdelta(x)
M=size(x,2); d=zeros(size(x));for k=1:2,d=d+k*(x(:,min(M,(1:M)+k))-x(:,max(1,(1:M)-k)));end;d=d/10;
end
function [a,e]=lpc_ac(ac,p)
r0=max(real(ac(1)),0); if r0<1e-14,a=zeros(p,1);e=1e-14;return,end
C=toeplitz(ac(1:p)); C=C+max(1e-10,r0*1e-6)*eye(p); a=C\ac(2:p+1); e=max(r0-a'*ac(2:p+1),1e-14);
end
function z=lpcc(a,e,K)
[p,M]=size(a); z=zeros(K,M); z(1,:)=.5*log(max(e,1e-14));
for n=1:K-1
    if n<=p,z(n+1,:)=a(n,:);end
    for k=max(1,n-p):n-1,z(n+1,:)=z(n+1,:)+(k/n)*z(k+1,:).*a(n-k,:);end
end
end
function r=linear_subspace(name,b)
D=b.lm'; mu=mean(D,1); A=D-mu; [U,S,V]=svd(A,'econ'); sv=diag(S); d=numel(sv); U=U(:,1:d); V=V(:,1:d); S=S(1:d,1:d); q=min(b.cfg.pcaRank,d); den=max(sum(sv.^2),eps);
if strcmp(name,'SVD'), vals=sv; basis=V; score=U*S; note='Economy SVD of centered 26 log-Mel features (frames x bands).'; ylabel='Singular value';
elseif strcmp(name,'PCA'), vals=sv.^2/max(size(A,1)-1,1); basis=V;score=A*basis;note='PCA from SVD of identical centered log-Mel feature matrix; no variance scaling.';ylabel='Eigenvalue';
else
    C=A'*A/max(size(A,1)-1,1); [basis,E]=eig((C+C')/2); [vals,ix]=sort(max(diag(E),0),'descend');basis=basis(:,ix);score=A*basis;note='Sample KLT from eigendecomposition of identical covariance; equivalent to PCA up to sign/degenerate subspace.';ylabel='Eigenvalue';
end
q=min(q,size(basis,2)); recon=score(:,1:q)*basis(:,1:q)'+mu; err=norm(D-recon,'fro')/max(norm(A,'fro'),eps);
r=make(name,'line',(1:numel(vals))',[],vals,note,{'Retained dimension',q,'count';'Retained centered variance',100*sum(sv(1:q).^2)/den,'%';'Centered reconstruction relative error',err,'ratio'}); r.xlabel='Component index';r.ylabel=ylabel;r.extra=struct('scores',single(score),'basis',basis,'mean',mu,'singularValues',sv,'reconstructed',single(recon),'rank',q,'originalFeatures',single(D));
end
function r=ssa_method(b)
N=min(b.N,max(32,round(b.cfg.ssaSec*b.fs))); x=b.x(1:N); L=min(b.cfg.ssaWindow,floor(N/2)); K=N-L+1; A=x((1:L)'+(0:K-1)); [U,S,V]=svd(A,'econ'); sv=diag(S); q=min(b.cfg.ssaRank,numel(sv)); Ar=U(:,1:q)*S(1:q,1:q)*V(:,1:q)'; idx=(1:L)'+(0:K-1); w=accumarray(idx(:),1,[N,1]); rec=accumarray(idx(:),Ar(:),[N,1])./w;
% Full group reconstruction via retained + discarded, and individual dominant components.
components=zeros(N,min(q,6)); for i=1:size(components,2), tmp=sv(i)*U(:,i)*V(:,i)'; components(:,i)=accumarray(idx(:),tmp(:),[N,1])./w; end
r=make('SSA','line',b.t(1:N),[],[x,rec,x-rec],sprintf('First %.3f s; Hankel L=%d, rank=%d; residual is not validated noise.',N/b.fs,L,q),{'Retained trajectory energy',100*sum(sv(1:q).^2)/max(sum(sv.^2),eps),'%';'Signal reconstruction relative error',norm(x-rec)/max(norm(x),eps),'ratio'});r.labels={'Original','Selected-rank reconstruction','Residual'};r.extra=struct('singularValues',sv,'components',single(components),'window',L,'rank',q);
end
function r=ica_method(b)
c=b.cfg; A=b.a; N=size(A,1); multi=size(A,2)>1;
if multi
    D=A; note='Multichannel instantaneous FastICA (not reverberant convolutional separation).'; ix=1:N;
else
    lag=round((0:c.icaLags-1)*max(1,b.fs*.001)); ix=(1+max(lag)):N; assert(numel(ix)>c.icaLags,'Too short for delay embedding.'); D=b.x(ix'-lag); note='Mono WAV: FastICA on delay-embedded observations; exploratory components, NOT physical speaker separation.';
end
D=D-mean(D,1); [~,S,V]=svd(D,'econ'); sv=diag(S); q=min(8,sum(sv>max(sv)*1e-8 & sv>1e-12)); assert(q>=2,'ICA needs at least two nondegenerate directions.'); basis=V(:,1:q); scale=sv(1:q)/sqrt(size(D,1)); Z=(D*basis)./scale';
% Deterministic symmetric FastICA, independent of global RNG state.
stream=RandStream('mt19937ar','Seed',c.seed); W=orthogonalize(randn(stream,q,q)); converged=false;
for it=1:250
    Y=Z*W'; G=tanh(Y); Wn=(G'*Z)/size(Z,1)-diag(mean(1-G.^2,1))*W; Wn=orthogonalize(Wn);
    change=max(abs(abs(diag(Wn*W'))-1)); W=Wn; if change<1e-6,converged=true;break,end
end
Sout=Z*W'; mix=W*(diag(scale)*basis'); recon=Sout*mix; er=norm(D-recon,'fro')/max(norm(D,'fro'),eps);
[j,~]=sampleidx(size(D,1),max(1000,b.cfg.maxTfColumns)); labels=arrayfun(@(k)sprintf('IC%d',k),1:q,'UniformOutput',false);
r=make('ICA','stack',b.t(ix(j)),[],Sout(j,:),sprintf('%s Converged=%d after %d iterations; source scale/order arbitrary.',note,converged,it),{'Components',q,'count';'Converged',double(converged),'boolean';'Observation reconstruction relative error',er,'ratio'});r.labels=labels;r.extra=struct('components',single(Sout),'time',b.t(ix),'unmixing',W*diag(1./scale)*basis','mixing',mix','converged',converged,'iterations',it,'mode',note);
end
function W=orthogonalize(W), [U,~,V]=svd(W,'econ'); W=U*V'; end
function r=emd_method(b)
N=min(b.N,max(32,round(b.cfg.emdSec*b.fs))); x=b.x(1:N); n=(1:N)'; res=x; imfs=zeros(N,0); counts=[];
for k=1:b.cfg.emdMaxIMF
    [hi,lo]=extrema(res); if numel(hi)<2||numel(lo)<2,break,end
    h=res;
    for it=1:60
        [hi,lo]=extrema(h); if numel(hi)<2||numel(lo)<2,break,end
        % Reflect extrema locations at endpoints; constant boundary extrapolation via reflected values.
        up=envinterp(n,hi,h); down=envinterp(n,lo,h); m=(up+down)/2; hn=h-m;
        sd=sum((h-hn).^2)/max(sum(h.^2),eps); h=hn;
        [hh,ll]=extrema(h); zc=sum(diff(h>=0)~=0);
        if abs(numel(hh)+numel(ll)-zc)<=1 && sd<.05,break,end
    end
    if norm(h)<1e-10*max(norm(x),eps),break,end
    imfs(:,end+1)=h; counts(end+1)=it; res=res-h; %#ok<AGROW>
end
rec=sum(imfs,2)+res; labels=[{'Original'},arrayfun(@(k)sprintf('IMF%d',k),1:size(imfs,2),'UniformOutput',false),{'Residual'}];
[j,~]=sampleidx(N,max(1000,b.cfg.maxTfColumns)); r=make('EMD','stack',b.t(j),[],[x(j),imfs(j,:),res(j)],sprintf('Educational cubic-spline sifting, reflected extrema, max 60 iterations/IMF; first %.3f s; IMF criteria approximate.',N/b.fs),{'IMF count',size(imfs,2),'count';'Full reconstruction relative error',norm(x-rec)/max(norm(x),eps),'ratio'});r.labels=labels;r.extra=struct('imfs',single(imfs),'residual',single(res),'time',b.t(1:N),'siftIterations',counts);
end
function [hi,lo]=extrema(x)
d=diff(x); s=sign(d); for k=2:numel(s),if s(k)==0,s(k)=s(k-1);end,end
hi=find(s(1:end-1)>0&s(2:end)<0)+1;lo=find(s(1:end-1)<0&s(2:end)>0)+1;
end
function y=envinterp(n,i,x)
i=i(:); a=[2-i(1);i;2*numel(n)-i(end)]; v=[x(i(1));x(i);x(i(end))]; y=interp1(a,v,n,'spline','extrap');
end
function drawresult(fig,r)
if strcmp(r.kind,'stack')
    n=size(r.z,2); tl=tiledlayout(fig,n,1,'TileSpacing','compact','Padding','compact');
    for i=1:n, ax=nexttile(tl); plot(ax,r.x,r.z(:,i),'LineWidth',.8); grid(ax,'on'); ylabel(ax,r.labels{i}); if i==n,xlabel(ax,r.xlabel);end,end
    title(tl,[r.name ' components']); return
end
ax=axes(fig);
switch r.kind
case 'tf'
    tfplot(ax,r); title(ax,[r.name ' | relative magnitude (dB)']);
case 'feature'
    if strcmp(r.name,'LPC')&&isfield(r.extra,'envelopeDb')
        delete(ax);tl=tiledlayout(fig,2,1,'TileSpacing','compact');ax=nexttile(tl);imagesc(ax,r.x,r.y,double(r.z));axis(ax,'xy');colorbar(ax);ylabel(ax,'Coefficient');title(ax,'LPC predictor coefficients');ax=nexttile(tl); imagesc(ax,r.x,r.extra.frequency,r.extra.envelopeDb);axis(ax,'xy');colorbar(ax);hold(ax,'on');plot(ax,r.x,r.extra.formantsHz','w.','MarkerSize',5);ylim(ax,[0,min(5000,max(r.extra.frequency))]);xlabel(ax,'Time (s)');ylabel(ax,'Hz');title(ax,'All-pole envelope (dB) and candidate formants (white)');return
    end
    imagesc(ax,r.x,r.y,double(r.z)); axis(ax,'xy'); colorbar(ax); xlabel(ax,'Time (s)'); ylabel(ax,'Feature index'); title(ax,[r.name ' | native coefficients']);
case 'bands'
    delete(ax); tl=tiledlayout(fig,2,1,'TileSpacing','compact'); ax=nexttile(tl);bar(ax,r.x,r.z); xlabel(ax,r.xlabel); ylabel(ax,r.ylabel); grid(ax,'on'); title(ax,[r.name ' | terminal coefficient energy']);
    if isfield(r.extra,'bandsHz')&&numel(r.x)<=16
        labs=compose('%.0f-%.0f',r.extra.bandsHz(:,1),r.extra.bandsHz(:,2)); xticks(ax,r.x); xticklabels(ax,labs); xtickangle(ax,45); xlabel(ax,'Nominal frequency band (Hz)');
    end
    ax=nexttile(tl); [~,ord]=sort(r.z,'descend'); ord=ord(1:min(6,numel(ord))); plot(ax,r.extra.subbandTime,r.extra.subbandWaveforms(:,ord));legend(ax,compose('Band %d',ord),'Location','best');xlabel(ax,'Time (s)');ylabel(ax,'Amplitude');title(ax,'Reconstructed contributions: up to six highest-energy bands (sampled)');grid(ax,'on');
otherwise
    if strcmp(r.name,'STE')
        delete(ax); tl=tiledlayout(fig,3,1,'TileSpacing','compact'); for k=1:3, ax=nexttile(tl);plot(ax,r.x,r.z(:,k));ylabel(ax,r.labels{k});grid(ax,'on');if k==3,xlabel(ax,r.xlabel);end,end; title(tl,'Short-time energy / mean square / RMS');return
    elseif any(strcmp(r.name,{'ACF','AMDF'}))
        delete(ax);tl=tiledlayout(fig,2,1,'TileSpacing','compact'); ax=nexttile(tl); imagesc(ax,r.x,r.extra.lag,r.extra.map);axis(ax,'xy');colorbar(ax);ylabel(ax,'Lag (samples)');title(ax,[r.name ' lag score']); ax=nexttile(tl); plot(ax,r.x,r.z,'.-');xlabel(ax,'Time (s)');ylabel(ax,'Candidate F0 (Hz)');grid(ax,'on');return
    end
    if strcmp(r.name,'FFT')
        delete(ax);tl=tiledlayout(fig,2,1,'TileSpacing','compact');ax=nexttile(tl);plot(ax,r.x,r.z);grid(ax,'on');xlabel(ax,'Hz');ylabel(ax,'Raw magnitude');title(ax,'Matched excerpt FFT');ax=nexttile(tl);plot(ax,r.extra.fullFrequency,20*log10(max(abs(r.extra.fullComplex),1e-10)));grid(ax,'on');xlabel(ax,'Hz');ylabel(ax,'Raw magnitude (dB)');title(ax,'Full selected segment FFT');return
    end
    plot(ax,r.x,r.z,'LineWidth',1); grid(ax,'on');xlabel(ax,r.xlabel);ylabel(ax,r.ylabel);title(ax,r.name,'Interpreter','none'); if ~isempty(r.labels),legend(ax,r.labels,'Location','best');end
end
end
function tfplot(ax,r)
a=abs(double(r.z)); d=20*log10(max(a/max(max(a(:)),eps),1e-4));
if numel(r.x)==1 || numel(r.y)==1
    imagesc(ax,r.x,r.y,d); axis(ax,'xy');
else
    % Surface uses actual nonuniform frequency coordinates unlike imagesc.
    [T,F]=meshgrid(r.x,r.y); surface(ax,T,F,zeros(size(d)),d,'EdgeColor','none');view(ax,2);axis(ax,'tight');set(ax,'YDir','normal');
end
clim(ax,[-70 0]);colormap(ax,parula(256));colorbar(ax);xlabel(ax,'Time (s)');ylabel(ax,'Frequency (Hz)');
end
function exportfig(fig,path)
exportgraphics(fig,path,'Resolution',180);
end
function [C,files]=comparisons(R,b,folder)
C=cell(0,4); files=cell(0,2); names=fieldnames(R);
% Each family has a visual overview even with partial selection.
[catalog,groups,labels]=speech_lab_catalog();
for g=1:5
    sel=catalog(groups==g & ismember(catalog,names)); if isempty(sel),continue,end
    fn=sprintf('Compare_%02d.png',g); fig=figure('Visible','off','Color','w','Position',[50 50 1350 850]);
    try
        switch g
        case 1
            tl=tiledlayout(fig,2,1,'TileSpacing','compact'); ax=nexttile(tl);hold(ax,'on'); leg={};
            for k={'STE','ZCR','TEO'}, nm=k{1}; if isfield(R,nm),r=R.(nm);v=double(r.z(:,1));v=(v-mean(v))/max(std(v),eps);plot(ax,r.x,v);leg{end+1}=nm;end,end
            if ~isempty(leg),legend(ax,leg,'Location','best');end;grid(ax,'on');ylabel(ax,'Standardized feature');title(ax,'Energy / crossings / signed TEO (shape only)');
            ax=nexttile(tl);hold(ax,'on');leg={}; for k={'ACF','AMDF'},nm=k{1};if isfield(R,nm),r=R.(nm);plot(ax,r.x,r.z,'.-');leg{end+1}=nm;end,end
            if ~isempty(leg),legend(ax,leg,'Location','best');end;grid(ax,'on');ylabel(ax,'Candidate F0 (Hz)');xlabel(ax,'Time (s)');
            if isfield(R,'ACF')&&isfield(R,'AMDF')
                a=double(R.ACF.z); d=double(R.AMDF.z);ok=isfinite(a)&isfinite(d)&a>0&d>0; cents=abs(1200*log2(a(ok)./d(ok))); C(end+1,:)={labels{g},'Joint candidate coverage (%)',mean(ok)*100,'Not VAD accuracy'}; C(end+1,:)={labels{g},'Pitch median absolute difference (cents)',medfinite(cents),'Agreement, not ground-truth error'}; if any(ok),C(end+1,:)={labels{g},'Within 100 cents (%)',100*mean(cents<=100),'Only joint candidates; not accuracy'};end
            end
        case 2
            tl=tiledlayout(fig,2,2,'TileSpacing','compact'); ax=nexttile(tl);hold(ax,'on');leg={};
            for k={'FT','DFT','FFT'},nm=k{1};if isfield(R,nm),r=R.(nm);v=abs(r.extra.complex);if strcmp(nm,'FT'),v=v*b.fs;end;plot(ax,r.x,v);leg{end+1}=nm;end,end
            if ~isempty(leg),legend(ax,leg,'Location','best');end;grid(ax,'on');xlabel(ax,'Hz');ylabel(ax,'Matched raw magnitude');title(ax,'FT (scaled by fs), DFT, FFT on same excerpt');
            ax=nexttile(tl);if isfield(R,'FFT'),r=R.FFT;plot(ax,r.extra.fullFrequency,20*log10(max(abs(r.extra.fullComplex),1e-10)));title(ax,'Whole selected segment FFT');xlabel(ax,'Hz');ylabel(ax,'Raw magnitude (dB)');grid(ax,'on');end
            ax=nexttile(tl);if isfield(R,'DCT'),plot(ax,R.DCT.x,R.DCT.z);title(ax,'DCT coefficients');grid(ax,'on');end
            ax=nexttile(tl);if isfield(R,'PSD'),plot(ax,R.PSD.x,R.PSD.z);title(ax,'Welch PSD');xlabel(ax,'Hz');ylabel(ax,'dB/Hz');grid(ax,'on');end
            if isfield(R,'DFT')&&isfield(R,'FFT'),a=R.DFT.extra.complex;d=R.FFT.extra.complex;C(end+1,:)={labels{g},'DFT vs FFT relative complex error',norm(a-d)/max(norm(d),eps),'Matched excerpt; numerical equivalence'};end
            if isfield(R,'PSD'),p=R.PSD.metrics;C(end+1,:)={labels{g},'PSD power consistency absolute error',abs(p{1,2}-p{2,2}),'Integrated PSD vs window-weighted time-domain power'};end
        case 3
            tl=tiledlayout(fig,'flow','TileSpacing','compact','Padding','compact');
            for i=1:numel(sel),r=R.(sel{i});ax=nexttile(tl);if strcmp(r.kind,'tf'),tfplot(ax,r);else,bar(ax,r.x,r.z);xlabel(ax,'Terminal band index');ylabel(ax,'Energy share (%)');end;title(ax,r.name);end
            for i=1:numel(sel),r=R.(sel{i});if strcmp(r.kind,'tf'),C(end+1,:)={labels{g},[r.name ' stored time step (ms)'],medfinite(diff(r.x))*1000,'Sampling grid, not physical resolution'};end,end
            if isfield(R,'DWT')&&isfield(R,'WPT'), C(end+1,:)={labels{g},'WPT / DWT terminal band count ratio',numel(R.WPT.x)/numel(R.DWT.x),'Same Haar level; nominal partition granularity'};end
            if isfield(R,'STFT')
                ref=R.STFT; for i=1:numel(sel), nm=sel{i}; r=R.(nm); if strcmp(nm,'STFT')||~strcmp(r.kind,'tf')||numel(r.x)<2||numel(ref.x)<2,continue,end
                    flo=max(min(r.y),min(ref.y)); fhi=min(max(r.y),max(ref.y)); ia=find(ref.y>=flo & ref.y<=fhi); ib=find(r.y>=flo & r.y<=fhi); if isempty(ia)||isempty(ib),continue,end
                    [~,ka]=max(abs(ref.z(ia,:)),[],1);[~,kb]=max(abs(r.z(ib,:)),[],1); ra=ref.y(ia(ka)); ra=ra(:); rb=r.y(ib(kb)); rb=interp1(r.x,rb(:),ref.x,'nearest',NaN); ok=isfinite(rb); if any(ok),C(end+1,:)={labels{g},[nm ' vs STFT dominant-bin median gap (Hz)'],median(abs(ra(ok)-rb(ok))),'Descriptive ridge gap in shared frequency range; NOT accuracy; normalization and band sampling differ'};end
                end
            end
        case 4
            tl=tiledlayout(fig,'flow','TileSpacing','compact','Padding','compact');
            for i=1:numel(sel),r=R.(sel{i});ax=nexttile(tl);imagesc(ax,r.x,r.y,r.z);axis(ax,'xy');colorbar(ax);title(ax,r.name);xlabel(ax,'Time (s)');ylabel(ax,'Feature index');end
            ax=nexttile(tl);hold(ax,'on');leg={}; for i=1:numel(sel),r=R.(sel{i});z=double(r.z);if size(z,2)<2,continue,end; z=(z-mean(z,2))./max(std(z,0,2),1e-10);d=sqrt(mean(diff(z,1,2).^2,1));plot(ax,r.x(2:end),d);leg{end+1}=r.name;end
            if ~isempty(leg),legend(ax,leg,'Location','best');end;title(ax,'Standardized frame-to-frame change');xlabel(ax,'Time (s)');ylabel(ax,'RMS feature change');grid(ax,'on');
            if isfield(R,'RASTA'),r=R.RASTA; a=double(r.extra.before); z=double(r.z); C(end+1,:)={labels{g},'RASTA mean absolute output / input',mean(abs(z(:)))/max(mean(abs(a(:))),eps),'Descriptive scale change; not noise suppression accuracy'}; ax=nexttile(tl);plot(ax,r.x,a(ceil(size(a,1)/2),:),r.x,z(ceil(size(z,1)/2),:));legend(ax,{'Before','After'});title(ax,'RASTA middle Bark band');xlabel(ax,'Time (s)');grid(ax,'on');end
        case 5
            tl=tiledlayout(fig,2,2,'TileSpacing','compact'); ax=nexttile(tl);hold(ax,'on');leg={};
            for k={'SVD','PCA','KLT'}, nm=k{1}; if isfield(R,nm),r=R.(nm);v=double(r.z);if strcmp(nm,'SVD'),v=v.^2;end;plot(ax,r.x,cumsum(v)/max(sum(v),eps)*100,'.-');leg{end+1}=nm;end,end
            if ~isempty(leg),legend(ax,leg,'Location','best');end;grid(ax,'on');xlabel(ax,'Rank');ylabel(ax,'Cumulative variance (%)');title(ax,'Same centered log-Mel data');
            ax=nexttile(tl);if isfield(R,'SSA'),r=R.SSA;plot(ax,r.x,r.z(:,1:2));legend(ax,{'Original','Rank reconstruction'});title(ax,'SSA (excerpt)');xlabel(ax,'Time (s)');end
            ax=nexttile(tl);if isfield(R,'ICA'),r=R.ICA;plot(ax,r.x,r.z);title(ax,'ICA component traces');xlabel(ax,'Time (s)');end
            ax=nexttile(tl);if isfield(R,'EMD'),r=R.EMD;plot(ax,r.x,r.z(:,2:end));title(ax,'EMD modes + residual (excerpt)');xlabel(ax,'Time (s)');end
            if isfield(R,'PCA')&&isfield(R,'KLT')
                a=double(R.PCA.z);v=double(R.KLT.z);a=[a;zeros(max(0,numel(v)-numel(a)),1)];v=[v;zeros(max(0,numel(a)-numel(v)),1)];C(end+1,:)={labels{g},'PCA vs KLT eigenvalue relative error',norm(a-v)/max(norm(v),eps),'Same covariance; expected numerical agreement'};
            end
        end
        title(tl,[labels{g} ' | descriptive comparison']);exportfig(fig,fullfile(folder,fn));files(end+1,:)={['Compare: ' labels{g}],fn};close(fig);
    catch ME
        if isgraphics(fig),close(fig);end;C(end+1,:)={labels{g},'Comparison plot error',NaN,ME.message};
    end
end
if isempty(C),C={'General','No matched metric available',NaN,'Select several related methods for matched comparisons.'};end
end
function write_report(out,path)
fid=fopen(path,'w','n','UTF-8'); assert(fid>0); clean=onCleanup(@()fclose(fid)); %#ok<NASGU>
m=out.metadata;
fprintf(fid,'<!doctype html><html lang="en"><head><meta charset="utf-8"><title>Speech Analysis Lab - by Rayyn Soliemani</title><style>body{font:15px Arial,sans-serif;max-width:1150px;margin:32px auto;padding:0 20px;color:#17283c}h1,h2{color:#174c69}table{border-collapse:collapse;width:100%%;font-size:13px}td,th{padding:7px;border:1px solid #d6dfe5;text-align:left}th{background:#e8f0f3}img{max-width:100%%;height:auto;border:1px solid #ddd}figure{margin:20px 0}small{color:#526372}</style></head><body>');
fprintf(fid,'<h1>Speech Analysis Lab v1.0 - by Rayyn Soliemani</h1><p>%s | %.3f s from %.3f s | %g Hz | %d channel(s) | %d frames</p>',esc(m.file),m.durationSec,m.offsetSec,m.analysisFs,m.channels,m.frames);
fprintf(fid,'<p><b>Interpretation:</b> descriptive comparisons, not accuracy or rankings. No reference transcript, F0 or clean target supplied. TF plots are individually normalized to their own maximum; colors cannot be compared as absolute amplitudes. Short SSA/EMD excerpts and sampled TF grids are documented below.</p>');
fprintf(fid,'<h2>Method status and parameters</h2>'); htmltable(fid,out.status); fprintf(fid,'<h2>Numeric metrics</h2>');htmltable(fid,out.metrics);fprintf(fid,'<h2>Matched comparisons</h2>');htmltable(fid,out.comparisons);
fprintf(fid,'<h2>Figures</h2>');for i=1:size(out.figures,1),fprintf(fid,'<figure><h3>%s</h3><img src="%s" alt="%s"></figure>',esc(out.figures{i,1}),esc(out.figures{i,2}),esc(out.figures{i,1}));end
fprintf(fid,'<h2>References and conventions</h2><p>Stockwell et al. (1996), doi:10.1109/78.492555; Li &amp; Zhang (2025), doi:10.1371/journal.pone.0317362; Davis &amp; Mermelstein (1980), doi:10.1109/TASSP.1980.1163420; Hermansky (1990), doi:10.1121/1.399423; Hermansky &amp; Morgan (1994), doi:10.1109/89.326616; Golyandina (2020), doi:10.1002/wics.1487; Hyvarinen (1999), doi:10.1109/72.761722; Huang et al. (1998), doi:10.1098/rspa.1998.0193.</p><p>See diagnostics.txt and metadata.json. Full sampled numerical outputs: analysis_results.mat.</p></body></html>');
end
function htmltable(fid,T)
fprintf(fid,'<table><thead><tr>');for j=1:width(T),fprintf(fid,'<th>%s</th>',esc(T.Properties.VariableNames{j}));end;fprintf(fid,'</tr></thead><tbody>');
for i=1:height(T),fprintf(fid,'<tr>');for j=1:width(T),v=T{i,j};if iscell(v),v=v{1};end;if isnumeric(v),v=num2str(v,7);end;fprintf(fid,'<td>%s</td>',esc(char(string(v))));end;fprintf(fid,'</tr>');end;fprintf(fid,'</tbody></table>');
end
function s=esc(s),s=strrep(char(s),'&','&amp;');s=strrep(s,'<','&lt;');s=strrep(s,'>','&gt;');s=strrep(s,'"','&quot;');end
