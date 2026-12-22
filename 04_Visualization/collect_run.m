function collect_run(jobDir,outDir)
%COLLECT_RUN Prepare plot data and paper tables from a completed Slurm job.
% Use the directory containing synthetic/ and/or field/. The observation and
% screening panels use the fixed inputs of the paired benchmark.
if nargin < 2, outDir = fullfile(jobDir,'PlotData'); end
assert(isfolder(jobDir) && ~isfolder(outDir) && ~isfile(outDir), ...
    'Specify an existing job and a new output directory.');
ref = fullfile(fileparts(fileparts(mfilename('fullpath'))),'03_Results');
for survey = ["Synthetic","Field"]
    source = fullfile(jobDir,lower(survey));
    if ~isfolder(source), continue; end
    assert(isfile(fullfile(source,'DONE')) && ~isfile(fullfile(source,'REVIEW')), ...
        'Incomplete or unverified job in %s.',source);
    output = fullfile(outDir,survey);
    mkdir(output);
    isField = survey=="Field";
    if isField
        fixed = ["Figure9.csv","Figure10.csv"];
    else
        fixed = ["Figure2.csv","Figure2-bodies.txt","Figure3.csv"];
    end
    for f = fixed
        copyfile(fullfile(ref,survey,f),fullfile(output,f));
    end
    build_panels(source,output,isField);
    fprintf('Collected %s in %s.\n',survey,output);
end
assert(isfolder(outDir),'No synthetic or field run found in %s.',jobDir);
end

function build_panels(source,out,isField)
methods = ["conventional","cmg-model","cmg-triquadric"];
names = ["synthetic","field"];
survey = char(names(1+isField));
grids = struct();
tables = table(); histories = table(); predictions = table();
sections = table(); profiles = table(); regions = table();
seconds = zeros(3,3);
for m = 1:3
    label = methods(m);
    for roundIndex = 1:3
        path = fullfile(source,"repeat-"+roundIndex,label);
        T = readtable(fullfile(path,'level_statistics.csv'),'TextType','string');
        assert(isequal(T.level,(1:3)') && all(T.method==label & T.survey==string(survey) & ...
            T.status=="converged" & T.cgls_capped_above_tol==0), 'Check %s.',path);
        % Time A on M3 alone. For B and C include all three grids and both transfers.
        if m==1
            seconds(m,roundIndex) = T.level_wall_s(3);
        else
            seconds(m,roundIndex) = T.cumulative_wall_s(3);
        end
        if roundIndex==1, first = T; end
    end
    if m==2, continue; end
    path = fullfile(source,'repeat-1',label);
    v = first(:,{'method','level','active_cells','initial_wrms','final_wrms','admm_steps','cgls_steps'});
    % The solver field cgls_steps counts the CGNR iterations reported in the paper.
    v.Properties.VariableNames = {'method','level','cells','initial_wrms','final_wrms','admm','cgnr'};
    v.valid = true(3,1);
    if isField
        v.primal = first.primal_ratio; v.dual = first.dual_ratio;
    end
    tables = [tables; v]; %#ok<AGROW>
    for level = 1:3
        if m==1 && level<3 && ~isField, continue; end
        tags = ["","_l2","_l3"];
        tag = tags(level);
        [M,x,y,z] = read_model(path,tag,first.active_cells(level));
        if isField
            [nearest,profile] = magnetic_sections(M,x,y,z,label,level);
            sections = [sections; nearest]; %#ok<AGROW>
            profiles = [profiles; profile]; %#ok<AGROW>
        end
        if m==1 && level<3, continue; end
        code = 'aq';
        key = sprintf('%s%d',survey(1),level);
        grids.([key 'x']) = x; grids.([key 'y']) = y; grids.([key 'z']) = z;
        grids.(sprintf('%c%c%d',survey(1),code(1+(m==3)),level)) = M;
        h = history_rows(path,label,tag,level,false);
        assert(h.cumulative_cgnr(end)==v.cgnr(level) && height(h)==v.admm(level),'Inconsistent iteration counts.');
        histories = [histories; h]; %#ok<AGROW>
    end
    D = readmatrix(fullfile(path,'survey_l3.txt'),'FileType','text');
    n = size(D,1);
    assert(isequal(size(D),[first.observations(3) 8]) && all(isfinite(D),'all'),'Invalid station output.');
    D(:,4:8) = D(:,4:8)*1e9;
    p = table(repmat(label,n,1),D(:,1),D(:,2),D(:,4),D(:,5),true(n,1), ...
        'VariableNames',{'method','x_m','y_m','observed_nT','predicted_nT','valid'});
    if isField
        p.residual_nT = D(:,6); p.effective_sigma_nT = D(:,7);
        xy = D(:,1:2);
        inside = all(min(xy-min(xy),max(xy)-xy)>=2000,2);
        mask = [inside ~inside true(n,1)];
        areas = ["interior","margin","all"];
        for j = 1:3
            r = D(mask(:,j),6)./D(mask(:,j),7);
            row = table(label,areas(j),numel(r),sqrt(mean(r.^2)),true, ...
                'VariableNames',{'method','area','stations','wrms','valid'});
            regions = [regions; row]; %#ok<AGROW>
        end
    else
        p.exact_nT = D(:,8); p.noise_nT = D(:,4)-D(:,8);
        p.prediction_error_nT = D(:,8)-D(:,5);
    end
    predictions = [predictions; p]; %#ok<AGROW>
end
assert(all(isfinite(seconds) & seconds>0,'all'),'Invalid elapsed time.');
% Compute the speedup within each round before taking the median.
speedup = seconds(1,:)./seconds;
times = table(methods',seconds(:,1),seconds(:,2),seconds(:,3),median(seconds,2), ...
    median(speedup,2),min(speedup,[],2),max(speedup,[],2), ...
    'VariableNames',{'method','round1_s','round2_s','round3_s','median_s', ...
    'paired_median_speedup','min_speedup','max_speedup'});
save(fullfile(out,[survey '.mat']),'-struct','grids','-v7');
if isField
    writetable(tables,fullfile(out,'Table4.csv'));
    writetable(sections,fullfile(out,'Table5.csv'));
    writetable(times([1 3],:),fullfile(out,'Table6.csv'));
    writetable(histories,fullfile(out,'Figure12.csv'));
    writetable(predictions,fullfile(out,'Figure13.csv'));
    writetable(regions,fullfile(out,'Figure13f.csv'));
    writetable(profiles,fullfile(out,'Figure14.csv'));
else
    writetable(tables,fullfile(out,'Table1.csv'));
    writetable(times,fullfile(out,'Table3.csv'));
    writetable(histories,fullfile(out,'Figure5.csv'));
    writetable(predictions,fullfile(out,'Figure6.csv'));
    recovery(source,out,methods);
end
end

function [M,x,y,z] = read_model(folder,tag,nactive)
b = readmatrix(fullfile(folder,"basic_data"+tag+".txt"));
nx = b(7); ny = b(8); nz = b(9);
h = (b(2)-b(1))/nx;
x = b(1)+h*((1:nx)-0.5);
y = b(3)+h*((1:ny)-0.5);
z = b(5)+h*((1:nz)-0.5);
fid = fopen(fullfile(folder,"Inverse_solution_magnetic"+tag+".txt"),'rt');
assert(fid>=0,'Missing magnetization output in %s.',folder);
guard = onCleanup(@() fclose(fid));
values = textscan(fid,'%*f %*f %*f %f %*f %f');
id = values{2};
assert(numel(id)==nactive && all(diff(id)>0) && all(id>=1 & id<=nx*ny*nz) && ...
    all(isfinite(values{1})),'Invalid active cells.');
% Fortran cell numbers increase first along y, then x, then z.
M = nan(ny,nx,nz);
M(id) = values{1};
M = permute(M,[3 2 1]);
end

function h = history_rows(path,label,tag,level,includeInitial)
a = readtable(fullfile(path,"iteration_history"+tag+".csv"));
n = height(a);
h = table(repmat(label,n,1),repmat(level,n,1),a.iteration,a.wrms,a.primal_ratio, ...
    a.dual_ratio,cumsum(a.cgls_steps),true(n,1),'VariableNames', ...
    {'method','level','admm','wrms','primal','dual','cumulative_cgnr','valid'});
if includeInitial
    initial = readtable(fullfile(path,"optimality"+tag+".csv"));
    assert(initial.iteration(1)==0,'Missing initial sample.');
    h = [table(label,level,0,initial.wrms(1),initial.primal_ratio(1),NaN,0,true, ...
        'VariableNames',h.Properties.VariableNames); h];
end
end

function recovery(source,out,methods)
reset = fullfile(source,'last-transfer');
check = readtable(fullfile(reset,'transfer_check.csv'));
assert(height(check)==2 && all(check.matched==1),'Final transfer check failed.');
full = fullfile(source,'repeat-1',methods(3));
h = [history_rows(reset,"cmg-last-model","_l3",3,true); ...
     history_rows(full,methods(3),"_l3",3,true)];
writetable(h,fullfile(out,'Figure7.csv'));
errors = zeros(3,2); scores = zeros(20,3); metrics = table();
for j = 1:3
    path = fullfile(source,'repeat-1',methods(j));
    a = readtable(fullfile(path,'synthetic_metrics_initial.csv'));
    b = readtable(fullfile(path,'synthetic_metrics.csv'));
    errors(j,:) = [a.relative_l2_continuous_percent(end) b.relative_l2_continuous_percent(end)];
    c = readtable(fullfile(path,'synthetic_iou.csv'));
    assert(all(abs(c.threshold_Am(c.level==3)-(1:20)'/20)<1e-12),'Unexpected threshold sequence.');
    scores(:,j) = c.iou_abs_percent(c.level==3);
    if j~=2
        part = table(repmat(methods(j),3,1),b.level,b.iou_percent,b.relative_l2_continuous_percent, ...
            true(3,1),'VariableNames',{'method','level','iou_020_pct','relative_error_pct','valid'});
        metrics = [metrics; part]; %#ok<AGROW>
    end
end
writetable(metrics,fullfile(out,'Table2.csv'));
a = table(methods',errors(:,1),errors(:,2),true(3,1), ...
    'VariableNames',{'method','initial_error_pct','final_error_pct','valid'});
b = table((1:20)'/20,true(20,1),scores(:,1),scores(:,2),scores(:,3), ...
    scores(:,3)-scores(:,1),scores(:,3)-scores(:,2),'VariableNames', ...
    {'threshold_Am','valid','conventional','cmg-model','cmg-triquadric','C_minus_A_pp','C_minus_B_pp'});
writetable(a,fullfile(out,'Figure8a.csv'));
writetable(b,fullfile(out,'Figure8bc.csv'));
end

function [nearest,profile] = magnetic_sections(M,x,y,z,label,level)
% Table 5 uses the nearest column. Figure 14 interpolates to a fixed easting.
east = 555000;
[~,i] = min(abs(x-east));
j = find(x>east,1);
alpha = (east-x(j-1))/(x(j)-x(j-1));
interpolated = (1-alpha)*M(:,j-1,:) + alpha*M(:,j,:);
zones = ["south","north"];
limits = [4399000 4405000; 4406000 4411000];
profile = table(); summary = zeros(2,2);
for k = 1:2
    inside = y>=limits(k,1) & y<=limits(k,2);
    peaks = max(M(:,i,inside),[],3,'omitnan');
    peak = max(peaks,[],'omitnan');
    summary(k,:) = [peak z(find(peaks>=peak/2,1,'last'))/1000];
    if level==3
        p = max(interpolated(:,:,inside),[],3,'omitnan');
        ok = isfinite(p);
        depths = z(ok)'/1000;
        p = p(ok); n = numel(p);
        halfDepth = depths(find(p>=max(p)/2,1,'last'));
        part = table(repmat(label,n,1),repmat(zones(k),n,1),repmat(east,n,1), ...
            depths,p,repmat(max(p),n,1),repmat(halfDepth,n,1),true(n,1), ...
            'VariableNames',{'method','zone','easting_m','depth_km','max_Am','peak_Am','half_depth_km','valid'});
        profile = [profile; part]; %#ok<AGROW>
    end
end
nearest = table(label,level,x(i),true,summary(1,1),summary(1,2),summary(2,1),summary(2,2), ...
    'VariableNames',{'method','level','easting_m','valid','south_peak_Am','south_half_km','north_peak_Am','north_half_km'});
end
