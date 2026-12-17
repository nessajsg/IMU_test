function plot_semiblind(file,method)
% plot_semiblind(fullfile(out,'fits_2.mat'),'trigger')
% Switch methods with the menu. All plots use unshifted estimates.
R=load(file);
names=cellfun(@(q) string(q.method),R.fits);
if nargin<2, method="trigger"; end
b=find(names==string(method),1);
assert(~isempty(b),'Choose one of %s',strjoin(names,', '))
Y=R.D*R.scale; [n,m]=size(Y); t=(0:n-1)'/R.fs;
ch=R.ch(:); labels=compose('Ch %d',ch);
[folder,base]=fileparts(file);
tag=base;
meta=fullfile(folder,'settings.mat');
if isfile(meta)
    S=load(meta,'demo');
    if S.demo, tag=[tag '   SYNTHETIC DEMO']; else, tag=[tag '   Recorded data']; end
end
f=figure('Name',tag,'NumberTitle','off','Visible','on','Units','normalized',...
    'Position',[.05 .08 .90 .81],'Color','w');
uicontrol(f,'Style','popupmenu','Units','normalized','Position',[.02 .94 .22 .05],...
    'String',cellstr(names(:)),'Value',b,'Callback',@(src,evt) drawfit(src.Value));
uicontrol(f,'Style','text','Units','normalized','Position',[.26 .94 .72 .045],...
    'String',[tag '   |   Unaligned estimates   |   Reference ' char(labels(1))],...
    'FontWeight','bold','BackgroundColor','w');
left=uipanel(f,'Units','normalized','Position',[0 0 .49 .93],'BorderType','none','BackgroundColor','w');
right=uipanel(f,'Units','normalized','Position',[.49 0 .51 .93],'BorderType','none','BackgroundColor','w');
drawfit(b)
    function drawfit(j)
        delete(left.Children); delete(right.Children)
        q=R.fits{j};
        l=tiledlayout(left,3,1,'TileSpacing','compact');
        a=nexttile(l); plot(a,t,q.s); grid(a,'on')
        title(a,"Estimated source | "+names(j),'Interpreter','none')
        xlabel(a,'Window time (s)'); ylabel(a,'Model amplitude')
        a=nexttile(l); plot(a,1000*(0:size(q.g,1)-1)'/R.fs,q.g)
        title(a,'Estimated responses'); xlabel(a,'Relative response time (ms)')
        ylabel(a,'Model amplitude'); grid(a,'on'); legend(a,labels,'Location','best')
        a=nexttile(l);
        if ~isempty(q.h)
            plot(a,1000*(0:numel(q.h)-1)/R.fs,q.h)
            title(a,'Estimated single-blow signature h')
            xlabel(a,'Time from detected trigger (ms)'); ylabel(a,'Model amplitude')
        elseif startsWith(names(j),"accel_")
            plot(a,t,q.s,t,R.p,'--'); legend(a,'Source','Processed prior')
            title(a,'Source and accelerometer prior'); xlabel(a,'Window time (s)')
        else
            plot(a,t,Y-q.prediction); title(a,'Residuals by channel')
            xlabel(a,'Window time (s)'); legend(a,labels)
        end
        grid(a,'on')
        r=tiledlayout(right,m,1,'TileSpacing','compact');
        axesR=gobjects(m,1);
        for c=1:m
            a=nexttile(r); axesR(c)=a;
            plot(a,t,Y(:,c),'k',t,q.prediction(:,c),'r--')
            err=norm(Y(:,c)-q.prediction(:,c))/norm(Y(:,c));
            title(a,sprintf('Ch %d   |   Relative error %.2f%%',ch(c),100*err))
            ylabel(a,'Scaled signal'); grid(a,'on')
            if c==1, legend(a,'Observed','Reconstructed'); end
        end
        xlabel(a,'Window time (s)'); linkaxes(axesR,'x')
    end
end
