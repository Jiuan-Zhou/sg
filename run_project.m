function run_project(mode)
% RUN_PROJECT  Reproduce all tables and both report figures.
% run_project('figures')    Refresh figures and Table 1 after a full run.
% run_project('threshold')  Compute the speed threshold only.
outDir = fileparts(mfilename('fullpath'));
speeds = [0.2, 0.4, 0.6, 0.8];
spacings = [0.1, 0.05, 0.025];
L = 32;
T = 8;
if nargin
    mode = validatestring(mode,{'figures','threshold'});
    if strcmp(mode,'threshold')
        write_threshold_table(spacings,L,T,outDir);
        return
    end
    fine = readtable(fullfile(outDir,'results.csv'));
    diagnostics = readtable(fullfile(outDir,'width_diagnostics.csv'));
    h = spacings(end);
    v = 0.6;
    [measurement,profile] = solve_collision(v,h,L,T,true,0,false);
    ref = fine(abs(fine.v-v)<1e-12,:);
    assert(height(ref) == 1 && abs(measurement(5)-ref.peak) < 1e-8 ...
        && abs(profile.W-ref.W50) < 1e-8, ...
        'The numerical profile differs from the saved finest-grid results.');
    runs = readtable(fullfile(outDir,'refinement.csv'));
    fast = runs.v == speeds(end);
    write_diagnostic_table(runs(fast,:),diagnostics(diagnostics.v == speeds(end),:),outDir);
    plot_profiles(profile,outDir);
    plot_concentration_speeds(fine,diagnostics(abs(diagnostics.h-h)<1e-12,:),outDir);
    return
end
names = {'v','h','dt','t_collision','peak','peak_exact','peak_abs_error', ...
         'W50','W50_exact','W50_abs_error','energy','energy_initial','energy_rel_change'};
data = zeros(numel(speeds)*numel(spacings),numel(names));
testNames = {'v','h','W_exact','W_FD','W_Q','error_total','error_spatial_estimator', ...
             'error_profile','halfwidth_cell_fraction','F1_FD','F1_exact','F1_signed_error'};
testData = zeros(size(data,1),numel(testNames));
row = 0;
for v = speeds
    for h = spacings
        keep = v == 0.6 && h == spacings(end);
        [measurements,profiles,tests] = solve_collision(v,h,L,T,keep,0,false);
        row = row + 1;
        data(row,:) = measurements;
        testData(row,:) = tests;
        if keep
            selected = profiles;
        end
    end
end
allRuns = array2table(data,'VariableNames',names);
fine = allRuns(allRuns.h == spacings(end),:);
diagnostics = array2table(testData,'VariableNames',testNames);
writetable(diagnostics,fullfile(outDir,'width_diagnostics.csv'));
writetable(allRuns,fullfile(outDir,'refinement.csv'));
writetable(fine,fullfile(outDir,'results.csv'));
fast = allRuns.v == speeds(end);
write_refinement_table(allRuns(fast,:),outDir);
write_diagnostic_table(allRuns(fast,:),diagnostics(fast,:),outDir);
write_threshold_table(spacings,L,T,outDir);
halfSeparations = [3, 5, 9];
controlSpacings = [0.05, 0.025, 0.0125];
numPairs = numel(speeds)*numel(halfSeparations)*numel(controlSpacings);
launchData = zeros(numPairs,numel(names)+1);
matchedData = zeros(numPairs,numel(names));
tau = zeros(numPairs,1);
row = 0;
for a = halfSeparations
    for v = speeds
        g = 1/sqrt(1-v^2);
        for h = controlSpacings
            row = row + 1;
            tau(row) = asinh(v*sinh(g*a))/(g*v);
            launchData(row,:) = [a, solve_collision(v,h,64,a/v,false,a,false)];
            matchedData(row,:) = solve_collision(v,h,64,a/v,false,a,true);
        end
    end
end
launchRuns = array2table(launchData,'VariableNames',[{'half_separation'}, names]);
matchedRuns = array2table(matchedData,'VariableNames',names);
writetable(launchRuns(launchRuns.h == spacings(end),:),fullfile(outDir,'separated_launch.csv'));

paired = launchRuns(:,{'half_separation','v','h','dt'});
paired.tau = tau;
paired.elapsed_sep = launchRuns.t_collision;
paired.elapsed_matched = matchedRuns.t_collision;
paired.delta_t = paired.elapsed_sep - paired.elapsed_matched;
paired.peak_sep = launchRuns.peak;
paired.peak_matched = matchedRuns.peak;
paired.W50_sep = launchRuns.W50;
paired.W50_matched = matchedRuns.W50;
paired.peak_exact = launchRuns.peak_exact;
paired.W50_exact = launchRuns.W50_exact;
paired.delta_peak_pct = 100*(paired.peak_sep-paired.peak_matched)./paired.peak_exact;
paired.delta_W50_pct = 100*(paired.W50_sep-paired.W50_matched)./paired.W50_exact;
writetable(paired,fullfile(outDir,'paired_launch.csv'));
plot_profiles(selected,outDir);
plot_concentration_speeds(fine,diagnostics(diagnostics.h == spacings(end),:),outDir);
disp(fine(:,{'v','t_collision','peak','peak_exact','W50','W50_exact'}))
fprintf('Largest finest-grid relative errors: peak %.6f%%, W50 %.6f%%.\n', ...
    100*max(fine.peak_abs_error./fine.peak_exact), ...
    100*max(fine.W50_abs_error./fine.W50_exact));
end

function [measurements,profile,tests,F1] = solve_collision(v,h,L,T,keep,halfSeparation,matchVelocity)
dt = h/4;
x = linspace(-L,L,round(2*L/h)+1)';
mid = (numel(x)+1)/2;
g = 1/sqrt(1-v^2);
if halfSeparation == 0
    tStart = -T;
    q = sinh(-g*v*T)./(v*cosh(g*x));
    prev = -4*atan(q);
    prevVel = -4*g*cosh(g*v*T)./(cosh(g*x).*(1+q.^2));
else
    tStart = 0;
    left = g*(x+halfSeparation);
    right = g*(x-halfSeparation);
    prev = 4*atan(exp(left))-4*atan(exp(right));
    prevVel = -2*g*v*(1./cosh(left)+1./cosh(right));
    if matchVelocity
        % At launch, the superposed time derivative is r times the exact one.
        A = g*halfSeparation;
        r = v*cosh(A)/sqrt(1+v^2*sinh(A)^2);
        prevVel = prevVel/r;
    end
end
prev([1,end]) = 0;
prevVel([1,end]) = 0;
E0 = trapz(x,energy_density(prev,prevVel,h));
u = zeros(size(x));
u(2:end-1) = prev(2:end-1) + dt*prevVel(2:end-1) ...
             + 0.5*dt^2*wave_rhs(prev,h);
next = zeros(size(x));
profile = struct();
found = false;
if keep
    profile.x = x;
end
for n = 1:round((T+1)/dt)
    t = tStart+n*dt;
    next(2:end-1) = 2*u(2:end-1)-prev(2:end-1)+dt^2*wave_rhs(u,h);
    vel = (next-prev)/(2*dt);
    if keep && n == round((T-4)/dt)
        profile.incomingPhi = u;
        profile.incomingEnergy = energy_density(u,vel,h);
    end
    if prev(mid) > 0 && u(mid) <= 0
        a = prev(mid)/(prev(mid)-u(mid));
        tc = t-dt+a*dt;
        phi = prev+a*(u-prev);
        p = prevVel+a*(vel-prevVel);
        e = energy_density(phi,p,h);
        [W,E] = half_energy_width(x,e,h,mid);
        peak = max(e);
        exactPeak = 8*g^2;
        exactW = log(3)/g;
        measurements = [v,h,dt,tc,peak,exactPeak,abs(peak-exactPeak), ...
                        W,exactW,abs(W-exactW),E,E0,abs(E-E0)/E0];
        reference = exactPeak./cosh(g*x).^2;
        WQ = half_energy_width(x,reference,h,mid);
        halfSteps = round(0.5/h);
        window = (mid-halfSteps):(mid+halfSteps);
        F1 = trapz(x(window),e(window))/E;
        exactF1 = tanh(g/2);
        tests = [v,h,exactW,W,WQ,W-exactW,WQ-exactW,W-WQ, ...
                 mod(exactW/(2*h),1),F1,exactF1,F1-exactF1];
        found = true;
        if keep
            profile.phi = phi;
            profile.e = e;
            profile.W = W;
        end
        break
    end
    prev = u;
    u = next;
    prevVel = vel;
end
assert(found,'No downward centre crossing was found in the simulation.');
end

function [W,E] = half_energy_width(x,e,h,mid)
% By symmetry, the interval [0,W50/2] contains E/4.
E = trapz(x,e);
C = cumtrapz(x(mid:end),e(mid:end));
j = find(C >= E/4,1);
f = (E/4-C(j-1))/(C(j)-C(j-1));
W = 2*(x(mid+j-2)+f*h);
end

function f = wave_rhs(y,h)
f = (y(3:end)-2*y(2:end-1)+y(1:end-2))/h^2 - sin(y(2:end-1));
end

function e = energy_density(phi,p,h)
ux = zeros(size(phi));
ux(2:end-1) = (phi(3:end)-phi(1:end-2))/(2*h);
ux(1) = (-3*phi(1)+4*phi(2)-phi(3))/(2*h);
ux(end) = (3*phi(end)-4*phi(end-1)+phi(end-2))/(2*h);
e = p.^2/2 + ux.^2/2 + (1-cos(phi));
end

function write_threshold_table(spacings,L,T,outDir)
vExact = sqrt(1-1/log(3)^2);
tolerance = 1e-7;
rows = zeros(numel(spacings),8);
for k = 1:numel(spacings)
    h = spacings(k);
    lower = 0.4;
    upper = 0.6;
    [~,~,~,fLower] = solve_collision(lower,h,L,T,false,0,false);
    [~,~,~,fUpper] = solve_collision(upper,h,L,T,false,0,false);
    assert(fLower < 0.5 && fUpper >= 0.5,'The speeds do not bracket one half.');
    while upper-lower > tolerance
        mid = (lower+upper)/2;
        [~,~,~,fraction] = solve_collision(mid,h,L,T,false,0,false);
        if fraction < 0.5
            lower = mid;
            fLower = fraction;
        else
            upper = mid;
            fUpper = fraction;
        end
    end
    vNumerical = (lower+upper)/2;
    rows(k,:) = [h,lower,upper,fLower,fUpper,vNumerical,vExact,vNumerical-vExact];
end
thresholds = array2table(rows,'VariableNames',{'h','v_lower','v_upper', ...
    'F_lower','F_upper','v_numerical','v_exact','signed_error'});
writetable(thresholds,fullfile(outDir,'threshold.csv'));
disp(thresholds(:,{'h','v_numerical','v_exact','signed_error'}))
end

function write_refinement_table(R,outDir)
file = fopen(fullfile(outDir,'refinement_rows.tex'),'w');
assert(file >= 0,'Could not write the refinement table.');
closer = onCleanup(@() fclose(file));
for i = 1:height(R)
    fprintf(file,'%.3f & %.5f & %.5f & %.6f & %.6f ', ...
        R.h(i),R.peak(i),R.peak_abs_error(i),R.W50(i),R.W50_abs_error(i));
    fprintf(file,'%s\n','\\');
end
end

function write_diagnostic_table(R,D,outDir)
file = fopen(fullfile(outDir,'diagnostic_rows.tex'),'w');
assert(file >= 0,'Could not write the diagnostic table.');
closer = onCleanup(@() fclose(file));
for i = 1:height(D)
    % Width errors are in units of 10^-3. The peak error is unscaled.
    fprintf(file,'%.3f & %.5f & $%+.3f$ & $%+.3f$ & $%+.3f$ ', ...
        D.h(i),R.peak_abs_error(i),1e3*D.error_spatial_estimator(i), ...
        1e3*D.error_profile(i),1e3*D.error_total(i));
    fprintf(file,'%s\n','\\');
end
end

function plot_profiles(s,outDir)
v = 0.6;
g = 1/sqrt(1-v^2);
peak = 8*g^2;
ink = [32 43 51]/255;
navy = [25 59 83]/255;
rust = [182 77 24]/255;
slate = [78 96 108]/255;
ochre = [133 80 26]/255;
paleOchre = [249 230 194]/255;
fig = figure('Color','white','Units','inches','Position',[0.5 0.5 7.15 2.86], ...
    'Visible','off');

x = linspace(-4,4,801);
t = linspace(-4,4,801)';
q = sinh(g*v*t)./(v*cosh(g*x));
pt = -4*g*cosh(g*v*t)./(cosh(g*x).*(1+q.^2));
px = 4*g*q.*tanh(g*x)./(1+q.^2);
density = (pt.^2 + px.^2)/2 + 1-cos(4*atan(q));
mapPosition = [0.076 0.207 0.278 0.689];
map = axes(fig,'Position',mapPosition);
imagesc(map,x,t,density);
map.YDir = 'normal';
hold(map,'on');
tone = [249 251 249; 218 236 229; 172 214 202; 117 186 178; ...
         68 151 157; 41 116 141; 32 80 116; 24 48 78]/255;
colormap(map,interp1(linspace(0,1,size(tone,1)),tone,linspace(0,1,256)));
clim(map,[0 peak]);
plot(map,[-4 -0.95],[0 0],'--','Color',slate,'LineWidth',0.8);
plot(map,[0.95 4],[0 0],'--','Color',slate,'LineWidth',0.8);
plot(map,0,0,'o','MarkerSize',4.2,'MarkerEdgeColor','white','LineWidth',1.1);
text(map,-3.74,0.48,'$t=0$','Interpreter','latex','FontSize',10.1,'Color',ink);
xlim(map,[-4 4]); ylim(map,[-4 4]);
xticks(map,-4:2:4); yticks(map,-4:2:4);
xlabel(map,'Position, {\it x}','Interpreter','tex','FontSize',10.6);
ylabel(map,'Time, {\it t}','Interpreter','tex','FontSize',10.6);
format_profile_axes(map,ink);
profile_heading(map,'(a)','Collision in space and time');

bar = colorbar(map);
bar.Units = 'normalized';
bar.Position = [0.367 0.207 0.013 0.689];
bar.Ticks = [0 peak/2 peak]; bar.TickLabels = {'0','6.25','12.5'};
bar.FontName = 'Helvetica'; bar.FontSize = 9.5;
bar.Color = slate; bar.LineWidth = 0.48; bar.TickLength = 0.025;
bar.Title.String = '$e$'; bar.Title.Interpreter = 'latex'; bar.Title.FontSize = 10.8;
map.Position = mapPosition;

ax = axes(fig,'Position',[0.535 0.207 0.451 0.689]); hold(ax,'on');
xlim(ax,[-3 3]); ylim(ax,[0 15.1]);
xticks(ax,-3:3); yticks(ax,[0 4 8 12]);
xlabel(ax,'Position, {\it x}','Interpreter','tex','FontSize',10.6);
ylabel(ax,'Energy density, {\it e}','Interpreter','tex','FontSize',10.6);
format_profile_axes(ax,ink);
profile_heading(ax,'(b)','At collision');

r = s.W/2;
inside = (s.x > -r) & (s.x < r);
xf = [-r; s.x(inside); r];
ef = interp1(s.x,s.e,xf);
patch(ax,[xf; flipud(xf)],[ef; zeros(size(ef))],paleOchre,'EdgeColor','none');
level = 14.25;
for k = [1 numel(xf)]
    plot(ax,[xf(k) xf(k)],[0 ef(k)],'-','Color',[0.73 0.58 0.38],'LineWidth',0.56);
    plot(ax,[xf(k) xf(k)],[ef(k) level],':','Color',ochre,'LineWidth',0.7);
    plot(ax,[xf(k) xf(k)],[level-0.29 level+0.29],'-','Color',ochre,'LineWidth',1.0);
end
plot(ax,[-r r],[level level],'-','Color',ochre,'LineWidth',1.05);
text(ax,r+0.13,level,sprintf('$W_{50}=%.3f$',s.W),'Color',ochre,...
     'FontSize',10.1,'Interpreter','latex','VerticalAlignment','middle');
text(ax,0,3.1,'$E/2$','HorizontalAlignment','center','Interpreter','latex', ...
     'Color',ochre,'FontSize',10.1);

xLine = linspace(-3,3,801);
isolated = plot(ax,xLine,4*g^2./cosh(g*xLine).^2,'--','Color',slate,'LineWidth',1.25);
exact = plot(ax,xLine,peak./cosh(g*xLine).^2,'-','Color',navy,'LineWidth',1.85);
mid = (numel(s.x)+1)/2;
i = mid+(-120:12:120);
measured = plot(ax,s.x(i),s.e(i),'o','LineStyle','none','Color',rust, ...
     'MarkerFaceColor','white','MarkerSize',3.6,'LineWidth',1.05);
plot(ax,[0.07 0.77 0.94],[peak 12.75 12.75],'-','Color',slate,'LineWidth',0.60);
text(ax,1.00,12.75,sprintf('$P=%.1f$',peak),'Interpreter','latex', ...
     'Color',navy,'FontSize',10.1,'VerticalAlignment','middle');
key = legend(ax,[exact measured isolated],{'Exact pair','Numerical','Isolated kink'}, ...
    'Location','northwest','Box','off','FontName','Helvetica','FontSize',9.55, ...
    'TextColor',ink,'Color','none');
key.ItemTokenSize = [14 7];
exportgraphics(fig,fullfile(outDir,'collision_profiles.pdf'),'ContentType','vector', ...
    'BackgroundColor','white','Resolution',450);
close(fig)
end

function format_profile_axes(ax,ink)
set(ax,'FontName','Helvetica','FontSize',10.0,'TickDir','out','Box','off', ...
    'LineWidth',0.66,'TickLength',[0.018 0.018],'Layer','top', ...
    'XColor',ink,'YColor',ink);
end

function profile_heading(ax,letter,label)
text(ax,0,1.075,['{\bf ' letter '}  ' label],'Units','normalized', ...
     'HorizontalAlignment','left','VerticalAlignment','bottom', ...
     'Interpreter','tex','FontName','Helvetica','FontSize',10.65, ...
     'Color',[0.115 0.15 0.17],'Clipping','off');
end

function plot_concentration_speeds(fine,fineTests,outDir)
fig = figure('Color','white','Units','inches','Position',[1 1 7.15 3.18], ...
    'Renderer','painters','Visible','off');
ink = [32 43 51]/255;
navy = [25 59 83]/255;
rust = [182 77 24]/255;
neutral = [68 86 98]/255;
gridInk = [217 222 223]/255;
rangeFill = [232 240 241]/255;
speeds = [0.2 0.4 0.6 0.8];
speedInk = [25 59 83; 132 78 140; 16 116 109; 182 77 24]/255;
lineStyle = {':','--','-.','-'};
base = {'FontName','Helvetica','FontSize',10,'TickDir','out','Box','off', ...
    'Color','white','LineWidth',0.65,'TickLength',[0.018 0.018], ...
    'XColor',ink,'YColor',ink,'Layer','top'};
left = axes(fig,'Position',[0.080 0.190 0.425 0.678],base{:});
hold(left,'on')
xlim(left,[0 2.5]); ylim(left,[0 1]);
xticks(left,0:0.5:2.5); yticks(left,0:0.25:1);
yticklabels(left,{'0','0.25','0.5','0.75','1'});
for y = [0.75 1]
    plot(left,[0 2.5],[y y],'-','Color',gridInk,'LineWidth',0.42);
end
plot(left,[0 2.5],[0.5 0.5],'-','Color',neutral,'LineWidth',0.70);
plot(left,[1 1],[0 0.725],':','Color',neutral,'LineWidth',0.72);
w = linspace(0,2.5,401);
measurements = zeros(size(speeds));
for k = 1:numel(speeds)
    speed = speeds(k);
    gamma = 1/sqrt(1-speed^2);
    plot(left,w,tanh(gamma*w/2),lineStyle{k}, ...
        'Color',speedInk(k,:),'LineWidth',1.5);
    measurements(k) = fineTests.F1_FD(abs(fineTests.v-speed)<1e-8);
end
for k = 1:numel(speeds)
    plot(left,1,measurements(k),'o','MarkerSize',3.25, ...
        'MarkerFaceColor','white','MarkerEdgeColor',speedInk(k,:), ...
        'LineWidth',0.85);
end
plot(left,[0.62 0.965],[0.765 measurements(end)+0.013],'-', ...
    'Color',speedInk(end,:),'LineWidth',0.6);
text(left,0.59,0.776,sprintf('%.1f%%',100*measurements(end)), ...
    'Color',speedInk(end,:),'FontName','Helvetica','FontSize',9.8, ...
    'HorizontalAlignment','right','VerticalAlignment','middle');
plot(left,[1.04 1.28],[measurements(1)-0.015 0.376],'-', ...
    'Color',speedInk(1,:),'LineWidth',0.6);
text(left,1.30,0.37,sprintf('%.1f%%',100*measurements(1)), ...
    'Color',speedInk(1,:),'FontName','Helvetica','FontSize',9.8, ...
    'VerticalAlignment','middle');
text(left,2.47,0.515,'50% of total energy', ...
    'Color',neutral,'FontName','Helvetica','FontSize',9.3, ...
    'HorizontalAlignment','right','VerticalAlignment','bottom');
text(left,0.95,0.047,'$w=1$','Color',neutral,'Interpreter','latex', ...
    'FontSize',9.8,'HorizontalAlignment','right','VerticalAlignment','bottom');
keyX = [1.30 1.92 1.30 1.92];
keyY = [0.185 0.185 0.075 0.075];
for k = 1:numel(speeds)
    plot(left,keyX(k)+[0 0.15],keyY(k)*[1 1],lineStyle{k}, ...
        'Color',speedInk(k,:),'LineWidth',1.5);
    text(left,keyX(k)+0.19,keyY(k),sprintf('$%.1f$',speeds(k)), ...
        'Interpreter','latex','FontSize',9.8,'Color',ink, ...
        'VerticalAlignment','middle');
end
text(left,1.30,0.286,'Incoming speed, {\it v}','Interpreter','tex', ...
    'Color',ink,'FontName','Helvetica','FontSize',9.4,'VerticalAlignment','middle');
xlabel(left,'Full interval width, {\it w}','Interpreter','tex','FontSize',10.6);
ylabel(left,'Energy fraction, {\it F_{v}(w)}','Interpreter','tex','FontSize',10.6);
text(left,0,1.086,'{\bf (a)}  Energy fraction in a centred interval', ...
    'Units','normalized','FontName','Helvetica','FontSize',10.65, ...
    'Color',ink,'VerticalAlignment','bottom','Clipping','off');

top = axes(fig,'Position',[0.618 0.604 0.357 0.264],base{:});
bottom = axes(fig,'Position',[0.618 0.190 0.357 0.264],base{:});
trendX = linspace(0,0.84,321);
limits = {[6 28],[0.55 1.31]};
tickValues = {[8 16 24],[0.6 0.8 1.0]};
tickLabels = {{'8','16','24'},{'0.6','0.8','1.0'}};
axesList = [top bottom];
trend = {8./(1-trendX.^2),log(3)*sqrt(1-trendX.^2)};
fd = {fine.peak,fine.W50};
vStar = sqrt(1 - 1/log(3)^2);
for j = 1:2
    ax = axesList(j);
    hold(ax,'on');
    xlim(ax,[0 0.84]); ylim(ax,limits{j});
    xticks(ax,0:0.2:0.8); yticks(ax,tickValues{j}); yticklabels(ax,tickLabels{j});
    patch(ax,[0.6 0.8 0.8 0.6],limits{j}([1 1 2 2]), ...
        rangeFill,'EdgeColor','none');
    for y = tickValues{j}
        leftEdge = 0;
        if j == 1 && y == 24
            leftEdge = 0.54;
        end
        plot(ax,[leftEdge 0.84],[y y],'-','Color',gridInk,'LineWidth',0.42);
    end
    if j == 2
        plot(ax,[vStar vStar],[limits{j}(1) 1],':','Color',neutral, ...
            'LineWidth',0.85);
    end
    plot(ax,trendX,trend{j},'-','Color',navy,'LineWidth',1.5);
    plot(ax,fine.v,fd{j},'o','MarkerSize',5.0,'LineWidth',1.05, ...
        'MarkerFaceColor','white','MarkerEdgeColor',rust);
end
xticklabels(top,{});
xlabel(bottom,'Incoming speed, {\it v}','Interpreter','tex','FontSize',10.6);
text(top,0,1.212,'{\bf (b)}  Peak density, {\it P}', ...
    'Units','normalized','FontName','Helvetica','FontSize',10.65,'Color',ink, ...
    'VerticalAlignment','bottom','Clipping','off');
text(bottom,0,1.10,'{\bf (c)}  Half-energy width, {\it W}_{50}', ...
    'Units','normalized','FontName','Helvetica','FontSize',10.65,'Color',ink, ...
    'VerticalAlignment','bottom','Clipping','off');
ratios = {'$P(0.8)/P(0.6)=16/9$','$W_{50}(0.8)/W_{50}(0.6)=3/4$'};
for j = 1:2
    text(axesList(j),0.036,0.85,ratios{j},'Units','normalized', ...
        'Interpreter','latex','Color',navy,'FontSize',9.85,'VerticalAlignment','middle');
end
text(bottom,0.033,0.715,sprintf('$v_* \\approx %.3f$',vStar), ...
    'Interpreter','latex','Color',neutral,'FontSize',10.1,'VerticalAlignment','middle');
plot(top,[0.030 0.095],[1 1]*13.55,'Color',navy,'LineWidth',1.5);
text(top,0.112,13.55,'Exact','FontName','Helvetica','FontSize',9.4, ...
    'Color',ink,'VerticalAlignment','middle');
plot(top,0.283,13.55,'o','MarkerSize',5,'LineWidth',1.05, ...
    'MarkerFaceColor','white','MarkerEdgeColor',rust);
text(top,0.308,13.55,'Numerical','FontName','Helvetica', ...
    'FontSize',9.4,'Color',ink,'VerticalAlignment','middle');
exportgraphics(fig,fullfile(outDir,'speed_dependence.pdf'),'ContentType','vector', ...
    'BackgroundColor','white');
close(fig)
end
