function Speech_Analysis_Lab()
% Launch COLEA-inspired independent speech analysis GUI (MATLAB R2025b).
[names,groups,labels]=speech_lab_catalog();
root=uifigure('Name','Speech Analysis Lab v1.0 - by Rayyn Soliemani','Position',[60 60 1280 800]);
g=uigridlayout(root,[3 2]);g.RowHeight={90,'1x',36};g.ColumnWidth={350,'1x'};g.Padding=[12 12 12 12];
head=uipanel(g,'Title','WAV source and analysis interval');head.Layout.Row=1;head.Layout.Column=[1 2];
h=uigridlayout(head,[2 8]);h.RowHeight={25,25};h.ColumnWidth={90,'1x',70,75,70,75,70,100};
btn=uibutton(h,'Text','Open WAV','ButtonPushedFcn',@loadwav);btn.Layout.Row=1;btn.Layout.Column=1;
pathfield=uieditfield(h,'text','Editable','off','Placeholder','Select a WAV file');pathfield.Layout.Row=1;pathfield.Layout.Column=[2 8];
q=uilabel(h,'Text','Start (s)');q.Layout.Row=2;q.Layout.Column=1;
start=uieditfield(h,'numeric','Value',0,'Limits',[0 Inf]);start.Layout.Row=2;start.Layout.Column=2;
q=uilabel(h,'Text','Length (s)');q.Layout.Row=2;q.Layout.Column=3;
duration=uieditfield(h,'numeric','Value',10,'Limits',[.01 30]);duration.Layout.Row=2;duration.Layout.Column=4;
q=uilabel(h,'Text','Target Hz');q.Layout.Row=2;q.Layout.Column=5;
rate=uidropdown(h,'Items',{'Original','8000','16000','24000','48000'},'Value','16000');rate.Layout.Row=2;rate.Layout.Column=6;
playBtn=uibutton(h,'Text','Play','ButtonPushedFcn',@playwav);playBtn.Layout.Row=2;playBtn.Layout.Column=7;
stopBtn=uibutton(h,'Text','Stop audio','ButtonPushedFcn',@stopwav);stopBtn.Layout.Row=2;stopBtn.Layout.Column=8;
left=uipanel(g,'Title','Analysis selection and settings');left.Layout.Row=2;left.Layout.Column=1;
l=uigridlayout(left,[10 2]);l.RowHeight={26,27,26,'1x',28,28,30,30,30,30};l.ColumnWidth={'1x','1x'};
cat=uidropdown(l,'Items',[{'All 5 families'},labels],'Value','All 5 families');cat.Layout.Row=1;cat.Layout.Column=[1 2];
add=uibutton(l,'Text','Add family','ButtonPushedFcn',@addfamily);add.Layout.Row=2;add.Layout.Column=1;
only=uibutton(l,'Text','Only family','ButtonPushedFcn',@onlyfamily);only.Layout.Row=2;only.Layout.Column=2;
q=uilabel(l,'Text','Ctrl / Shift to select individual methods');q.Layout.Row=3;q.Layout.Column=[1 2];
list=uilistbox(l,'Items',names,'Multiselect','on','Value',names);list.Layout.Row=4;list.Layout.Column=[1 2];
allbtn=uibutton(l,'Text','Select all','ButtonPushedFcn',@(~,~)setlist(names));allbtn.Layout.Row=5;allbtn.Layout.Column=1;
none=uibutton(l,'Text','Clear','ButtonPushedFcn',@(~,~)setlist({}));none.Layout.Row=5;none.Layout.Column=2;
q=uilabel(l,'Text','Frame / hop (ms)');q.Layout.Row=6;q.Layout.Column=1;
framepair=uieditfield(l,'text','Value','25, 10');framepair.Layout.Row=6;framepair.Layout.Column=2;
advanced=uibutton(l,'Text','Advanced settings','ButtonPushedFcn',@advancedsettings);advanced.Layout.Row=7;advanced.Layout.Column=[1 2];
choose=uibutton(l,'Text','Output parent folder','ButtonPushedFcn',@chooseout);choose.Layout.Row=8;choose.Layout.Column=[1 2];
runbtn=uibutton(l,'Text','RUN SELECTED METHODS','FontWeight','bold','BackgroundColor',[.12 .40 .55],'FontColor',[1 1 1],'ButtonPushedFcn',@runanalysis);runbtn.Layout.Row=9;runbtn.Layout.Column=[1 2];
openbtn=uibutton(l,'Text','Open output folder','ButtonPushedFcn',@openfolder);openbtn.Layout.Row=10;openbtn.Layout.Column=[1 2];
right=uipanel(g,'Title','Results, comparisons and progress');right.Layout.Row=2;right.Layout.Column=2;
r=uigridlayout(right,[4 3]);r.RowHeight={30,'1x',105,32};r.ColumnWidth={'1x',110,115};
view=uidropdown(r,'Items',{'No results yet'},'ValueChangedFcn',@preview);view.Layout.Row=1;view.Layout.Column=1;
reportbtn=uibutton(r,'Text','HTML report','ButtonPushedFcn',@openreport);reportbtn.Layout.Row=1;reportbtn.Layout.Column=2;
matbtn=uibutton(r,'Text','Review ZIP','ButtonPushedFcn',@openzip);matbtn.Layout.Row=1;matbtn.Layout.Column=3;
ax=uiaxes(r);ax.Layout.Row=2;ax.Layout.Column=[1 3];ax.XTick=[];ax.YTick=[];title(ax,'Select a WAV file, then run analyses');
log=uitextarea(r,'Editable','off','Value',{'Ready. Select a WAV file.'});log.Layout.Row=3;log.Layout.Column=[1 3];
summary=uilabel(r,'Text','No run yet.');summary.Layout.Row=4;summary.Layout.Column=[1 3];
foot=uilabel(g,'Text','Output: PNG figures, CSV metrics, HTML report, MAT results, review_bundle.zip | No accuracy claims without reference data.');foot.Layout.Row=3;foot.Layout.Column=[1 2];
wav=''; folder=''; parent=pwd; output=[]; player=[]; cfg=struct(); running=false; root.CloseRequestFcn=@closelab;
    function closelab(~,~)
        if running,uialert(root,'Analysis is running. Close after it completes.','Analysis running');return,end
        stopwav();delete(root);
    end
    function loadwav(~,~)
        [f,p]=uigetfile({'*.wav;*.WAV','WAV audio (*.wav)'},'Select speech recording');if isequal(f,0),return,end
        wav=fullfile(p,f);pathfield.Value=wav;
        try
            i=audioinfo(wav);start.Value=0;duration.Value=max(.01,min(10,i.Duration)); append(sprintf('Loaded: %.3f s, %g Hz, %d channel(s)',i.Duration,i.SampleRate,i.NumChannels));
            [a,fs]=audioread(wav,[1 min(i.TotalSamples,max(1,round(min(i.Duration,3)*i.SampleRate)))]);cla(ax);plot(ax,(0:size(a,1)-1)/fs,a);grid(ax,'on');xlabel(ax,'Time (s)');ylabel(ax,'Amplitude');title(ax,'WAV preview (first 3 seconds)');
        catch ME,uialert(root,ME.message,'WAV error');end
    end
    function setlist(v),list.Value=v;end
    function sel=family()
        if strcmp(cat.Value,'All 5 families'),sel=names;else,sel=names(groups==find(strcmp(labels,cat.Value),1));end
    end
    function addfamily(~,~),list.Value=names(ismember(names,[cellstr(string(list.Value(:)))' family()]));end
    function onlyfamily(~,~),list.Value=family();end
    function advancedsettings(~,~)
        fields={'tfChannels','maxTfColumns','waveletLevel','lpcOrder','mfccCount','gstG','gstL','cqtB','sffPole','ssaSec','ssaWindow','ssaRank','emdSec','emdMaxIMF','pcaRank','icaLags','f0min','f0max'};
        def=[96 1500 4 12 13 2 .5 12 .98 .75 128 8 1 6 10 6 70 400]; vals=cell(size(fields));
        for k=1:numel(fields),if isfield(cfg,fields{k}),def(k)=cfg.(fields{k});end;vals{k}=num2str(def(k));end
        answer=inputdlg(fields,'Advanced analysis parameters',[1 45],vals);if isempty(answer),return,end
        vv=str2double(answer);if any(~isfinite(vv)),uialert(root,'Enter finite numeric values.','Invalid settings');return,end
        for k=1:numel(fields),cfg.(fields{k})=vv(k);end;append('Advanced settings saved; validated on Run.');
    end
    function chooseout(~,~),p=uigetdir(parent,'Select parent output folder');if ~isequal(p,0),parent=p;append(['Output parent: ' p]);end,end
    function runanalysis(~,~)
        if running,return,end
        if isempty(wav),uialert(root,'Select a WAV file first.','Missing WAV');return,end
        selected=list.Value;if isempty(selected),uialert(root,'Select at least one method.','No selection');return,end
        val=sscanf(strrep(framepair.Value,',',' '),'%f');if numel(val)~=2,uialert(root,'Use frame, hop (e.g. 25, 10).','Invalid frame settings');return,end
        cfg.startSec=start.Value;cfg.durationSec=duration.Value;cfg.frameMs=val(1);cfg.hopMs=val(2);
        if strcmp(rate.Value,'Original'),cfg.targetFs=0;else,cfg.targetFs=str2double(rate.Value);end
        folder=fullfile(parent,['SpeechLab_' datestr(now,'yyyymmdd_HHMMSSFFF')]);running=true;runbtn.Enable='off';btn.Enable='off';advanced.Enable='off';choose.Enable='off';
        guard=onCleanup(@unlock); %#ok<NASGU>
        log.Value={'Starting analysis...'};summary.Text='Running...';drawnow;
        try
            output=speech_lab_engine(wav,selected,cfg,folder,@append); view.Items=output.figures(:,1)';view.Value=view.Items{1};preview();
            summary.Text=sprintf('%d / %d methods OK. Output: %s',sum(strcmp(output.status.Status,'OK')),height(output.status),folder);
        catch ME
            append(getReport(ME,'extended','hyperlinks','off'));summary.Text='Run failed. Check log / diagnostics.';uialert(root,ME.message,'Analysis error');
        end
    end
    function unlock(),running=false;if isvalid(root),runbtn.Enable='on';btn.Enable='on';advanced.Enable='on';choose.Enable='on';end,end
    function append(s)
        if ~isvalid(root),return,end
        old=cellstr(string(log.Value));new=regexp(char(s),'\r?\n','split')';old=[old(:);new(:)];log.Value=old(max(1,numel(old)-99):end);drawnow limitrate;
    end
    function preview(varargin) %#ok<INUSD>
        if isempty(output),return,end
        i=find(strcmp(output.figures(:,1),view.Value),1);if isempty(i),return,end
        file=fullfile(output.folder,output.figures{i,2});if ~isfile(file),return,end
        im=imread(file);cla(ax);image(ax,im);axis(ax,'image');ax.XTick=[];ax.YTick=[];ax.XLabel.String='';ax.YLabel.String='';title(ax,view.Value,'Interpreter','none');
    end
    function playwav(~,~)
        if isempty(wav),return,end
        try,stopwav();i=audioinfo(wav);a1=round(start.Value*i.SampleRate)+1;a2=min(i.TotalSamples,a1+round(duration.Value*i.SampleRate)-1);[a,fs]=audioread(wav,[a1 a2]);player=audioplayer(a,fs);play(player);catch ME,uialert(root,ME.message,'Audio playback');end
    end
    function stopwav(varargin),if ~isempty(player),stop(player);end,end
    function openfolder(~,~),if isfolder(folder),openpath(folder);else,uialert(root,'Run an analysis first.','No output');end,end
    function openreport(~,~),p=fullfile(folder,'report.html');if isfile(p),web(p,'-browser');else,uialert(root,'No report yet.','No output');end,end
    function openzip(~,~),p=fullfile(folder,'review_bundle.zip');if isfile(p),openpath(folder);append(['Share this file: ' p]);else,uialert(root,'No review ZIP yet.','No output');end,end
    function openpath(p)
        if ispc,winopen(p);elseif ismac,system(['open "' p '"']);else,system(['xdg-open "' p '" &']);end
    end
end
