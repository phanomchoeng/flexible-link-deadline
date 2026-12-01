function revision_simulation(mode)
% Generate the revised manuscript results using the original fixed benchmark.
% Use 'redesign' to rerun the nominal FIR optimization and H-infinity search.
if nargin == 0
    mode = "paper";
end
mode = string(mode);
if ~isscalar(mode) || ~ismember(mode,["paper","redesign"])
    error('Use revision_simulation or revision_simulation(''redesign'').');
end
redesign = mode == "redesign";
root = fileparts(mfilename('fullpath'));
base = fullfile(root,'results');
modelFile = fullfile(base,'ieee_model_study.mat');
stressFile = fullfile(base,'ieee_stress_sensitivity.mat');
if ~isfile(modelFile) || ~isfile(stressFile)
    error('Run deadline_simulation in default mode before revision_simulation.');
end
D = load(modelFile);
S = load(stressFile);
assert(strcmp(D.meta.mode,'paper'), ...
    'Regenerate the baseline using deadline_simulation in default mode.');
assert(isequal(D.meta.caseFactors,S.meta.caseFactors) && ...
    isequal(D.Fs,S.Fs) && isequal(D.meta.reference,S.meta.reference), ...
    'The baseline MAT files do not describe the same benchmark.');
if redesign
    out = fullfile(root,'revision_redesign_results');
else
    out = fullfile(root,'revision_results');
end
if ~isfolder(out),mkdir(out);end
M=D.meta;t=M.t; r=M.reference; dt=M.dt;
a=M.motionStarts_s; targets=M.targets_rad; ends=a+1; deadlines=M.deadlines_s;
n=M.nominalCase; d=1:27; h=28:75;
names=["PIDF","PIDF + plant ZVD","PIDF + iISC","PIDF + scenario FIR","H-infinity original", ...
 "PIDF + quintic 1.25 s","PIDF + quintic 1.50 s","PIDF + nominal FIR", ...
 "PIDF + closed-loop ZVD","H-infinity sensitivity"];
kmax=numel(names);
Gs=[D.caseParameters;S.caseParameters]; responses=[D.responses;S.responses];
X0=[zeros(75,1);vertcat(S.scenarios.beta0_deg)]*pi/180;
Q=cellfun(@(p) plant(p),Gs,'UniformOutput',false);
C=M.pid;
pidLoops=cellfun(@(p) loop(p,C),Q,'UniformOutput',false);
newCmd=zeros(numel(t),5);
newCmd(:,1)=ref(t,a,targets,1.25);
newCmd(:,2)=ref(t,a,targets,1.5);
lag=0:.025:.5;
if redesign
    [w,obj,lpflag]=designNominal(D.responses{n,1},t,lag,targets,deadlines);
else
    w=[0.34379398707086628 0 0 0 0 0 0 0 0 0.27153768756766078 0 0.031960145533035167 0 0 0 0 0 0 0 0 0.35270817982843777];
    obj=0.0066513464560059108;
    lpflag=1;
end
newCmd(:,3)=shape(t,r,lag,w);
[V,E]=eig(pidLoops{n}.A); poles=diag(E); W=V\eye(size(V));
pc=find(imag(poles)>1e-6); flexPart=sum(abs(V(3:4,:).*W(:,3:4).'),1); [~,ix]=max(flexPart(pc)); pole=poles(pc(ix)); 
assert(abs(pole-(-2.179+16.716i))<.02,'Selected pole differs from the reported flexible mode');
att=exp(real(pole)*pi/imag(pole)); zdelay=(0:2)*pi/imag(pole); zw=[1 2*att att^2]/(1+att)^2;
newCmd(:,4)=shape(t,r,zdelay,zw);newCmd(:,5)=r;

if redesign
    [Ks,cand]=searchHinf(Q,n,d,r,t,M,targets,deadlines);
else
    [Ks,cand]=fixedHinf();
end
writetable(cand,fullfile(out,'hinf_design_search.csv'));

for j=1:numel(Q)
 for k=6:kmax
  sys=pidLoops{j};
  if k==10,sys=loop(Q{j},Ks);end
  responses{j,k}=sim(sys,newCmd(:,k-5),t,X0(j));
 end
end
partition=[repmat("Design",27,1);repmat("Evaluation",48,1);repmat("Stress",6,1)];
durations=[1 1+D.Fs{2}.d(end) NaN 1.5 1 1.25 1.5 1+max(lag(w>1e-8)) 1+zdelay(end) 1];
row=0; rr=cell(81*kmax,14);
mr=cell(81*kmax*3,17); mrow=0;
sweep=zeros(81,kmax,3,3,3,3); 
pv=[.45 .9 1.35]; bv=[.01 .025 .05]; allowance=[.7 .9 1.1]; dwell=.2;
idx=@(u) round(u/dt)+1;
for j=1:81
 for k=1:kmax
  y=responses{j,k}; stable=all(isfinite(y(:)));
  b=y(:,2)*180/pi; th=y(:,1)*180/pi; v=y(:,3); tg=targets*180/pi;
  ydot=gradient(b,dt);
  e=abs(th(idx(deadlines))'-tg);
  row=row+1;
  rr(row,:)={partition(j),j,names(k),stable,sqrt(mean((y(t<=7,1)-r(t<=7)).^2))/max(abs(r)), ...
      sqrt(mean(b.^2)),max(abs(b)),max(abs(v)),max(abs(diff(v)))/dt, ...
      sum(e<=.9),max(e),10-max(abs(v)),.9-max(e),durations(k)};
  for m=1:3
   mrow=mrow+1; hi=idx(8); if m<3, hi=idx(a(m+1))-1;end
   iw=idx(deadlines(m)):idx(deadlines(m)+dwell);
   ix0=idx(ends(m)):hi; ix1=idx(deadlines(m)):hi;
   ip=idx(a(m)):hi;
   tipErr=abs(th(iw)+b(iw)-tg(m));
   mr(mrow,:)={partition(j),j,names(k),m,stable,e(m),.9-e(m),...
       max(abs(b(ix0))),sqrt(mean(b(ix0).^2)),max(abs(b(ix1))),sqrt(mean(b(ix1).^2)), ...
       max(abs(th(iw)-tg(m))),max(abs(b(iw))),max(abs(ydot(iw))),max(tipErr),...
       sqrt(mean((y(ip,1)-r(ip)).^2))/max(abs(r)), ...
       stable && max(abs(th(iw)-tg(m)))<=.9 && max(abs(b(iw)))<=.025};
   for f=1:3
    iw=idx(ends(m)+allowance(f)):idx(ends(m)+allowance(f)+dwell);
    sweep(j,k,m,f,:,:)=reshape(stable & (max(abs(th(iw)-tg(m)))<=pv(:)) & (max(abs(b(iw)))<=bv),1,1,1,1,3,3);
   end
  end
 end
end
caseTbl=cell2table(rr,'VariableNames',{'Set','Case','Method','Stable','NRMSE','Flexure_RMS_deg','Peak_flexure_deg','Peak_voltage_V','Peak_rate_V_s','Instant_pass','Worst_instant_error_deg','Voltage_margin_V','Endpoint_margin_deg','Finite_command_duration_s'});
motion=cell2table(mr,'VariableNames',{'Set','Case','Method','Motion','Stable','Instant_error_deg','Instant_margin_deg','Peak_beta_after_original_ref_deg','RMS_beta_after_original_ref_deg','Peak_beta_after_deadline_deg','RMS_beta_after_deadline_deg','Dwell_peak_hub_error_deg','Dwell_peak_beta_deg','Dwell_peak_beta_rate_deg_s','Dwell_peak_link_orientation_error_deg','Motion_NRMSE','Dwell_pass'});
writetable(caseTbl,fullfile(out,'case_metrics.csv'));writetable(motion,fullfile(out,'motion_metrics.csv'));
summ={}; ms={}; swe={}; pair={}; sets={n,d,h,76:81}; labs=["Nominal","Design","Evaluation","Stress"];
for u=1:4
 ids=sets{u};
 for k=1:kmax
  z=caseTbl(ismember(caseTbl.Case,ids)&caseTbl.Method==names(k),:);
  mo=motion(ismember(motion.Case,ids)&motion.Method==names(k),:);
  summ(end+1,:)={labs(u),names(k),height(z),sum(z.Stable),mean(z.NRMSE,'omitnan'),max(z.NRMSE),...
   mean(z.Flexure_RMS_deg,'omitnan'),max(z.Flexure_RMS_deg),mean(z.Peak_flexure_deg,'omitnan'),max(z.Peak_flexure_deg),...
   max(z.Peak_voltage_V),max(z.Peak_rate_V_s),max(z.Worst_instant_error_deg),...
   sum(z.Instant_pass),sum(z.Instant_pass==3),sum(mo.Dwell_pass),sum(all(reshape(mo.Dwell_pass,3,[]),1))};
  for m=1:3
   v=mo(mo.Motion==m,:);
   ms(end+1,:)={labs(u),names(k),m,sum(v.Stable & v.Instant_error_deg<=.9),sum(v.Dwell_pass),...
    min(v.Instant_error_deg),max(v.Instant_error_deg),min(v.Instant_margin_deg),...
    max(v.Peak_beta_after_original_ref_deg),max(v.Peak_beta_after_deadline_deg), ...
    max(v.Dwell_peak_beta_rate_deg_s),max(v.Dwell_peak_link_orientation_error_deg)};
  end
  for f=1:3
   for ip=1:3
    for ib=1:3
     pass=reshape(sweep(ids,k,:,f,ip,ib),[],3);
     swe(end+1,:)={labs(u),names(k),allowance(f),pv(ip),bv(ib),sum(pass,'all'),sum(all(pass,2))};
    end
   end
  end
 end
 for comp=[1 7 8]
  lhs=caseTbl(ismember(caseTbl.Case,ids)&caseTbl.Method==names(4),:);
  rhs=caseTbl(ismember(caseTbl.Case,ids)&caseTbl.Method==names(comp),:);
  assert(isequal(lhs.Case,rhs.Case));
  for metric=["NRMSE","Flexure_RMS_deg","Peak_flexure_deg","Peak_voltage_V","Worst_instant_error_deg"]
   delta=lhs.(metric)-rhs.(metric);
   pct=100*delta./rhs.(metric);
   pair(end+1,:)={labs(u),names(comp),metric,numel(delta),sum(delta<-1e-10),sum(delta>1e-10),mean(delta),max(delta),max(0,max(pct)),min(pct)};
  end
 end
end
T=cell2table(summ,'VariableNames',{'Set','Method','Cases','Stable_cases','Mean_NRMSE','Worst_NRMSE','Mean_flexure_RMS_deg','Worst_flexure_RMS_deg','Mean_peak_flexure_deg','Worst_peak_flexure_deg','Worst_peak_voltage_V','Worst_peak_rate_V_s','Worst_instant_error_deg','Instant_motion_passes','Instant_all_motion_cases','Dwell_motion_passes','Dwell_all_motion_cases'});
writetable(T,fullfile(out,'comparison_summary.csv'));
writetable(cell2table(ms,'VariableNames',{'Set','Method','Motion','Instant_passes','Dwell_passes','Min_instant_error_deg','Max_instant_error_deg','Min_instant_margin_deg','Worst_peak_beta_after_original_ref_deg','Worst_peak_beta_after_deadline_deg','Worst_dwell_beta_rate_deg_s','Worst_dwell_link_orientation_error_deg'}),fullfile(out,'by_motion_summary.csv'));
writetable(cell2table(swe,'VariableNames',{'Set','Method','Allowance_s','Hub_tolerance_deg','Flexure_tolerance_deg','Motion_passes','All_motion_cases'}),fullfile(out,'completion_sensitivity.csv'));
writetable(cell2table(pair,'VariableNames',{'Set','Comparator','Metric','Cases','FIR_better','FIR_worse','Mean_FIR_minus_comparator','Max_FIR_minus_comparator','Largest_FIR_degradation_pct','Min_FIR_relative_change_pct'}),fullfile(out,'paired_comparison.csv'));
dg=M.caseFactors(d,:); sampled=cellfun(@(y) max(abs(y(1:5:end,2))),responses(d,4)); full=cellfun(@(y) max(abs(y(:,2))),responses(d,4));
[so,is]=max(sampled);[sp,jf]=max(full);
assert(abs(so-M.LPobjective_rad)<1e-7);
z=caseTbl(caseTbl.Set=="Design"&caseTbl.Method==names(4),:);
vm=cellfun(@(y) max(abs(y(1:5:end,3))),responses(d,4));
[~,iv]=max(vm); [~,ie]=min(z.Endpoint_margin_deg);
audit=table(M.LPobjective_rad,so,so*180/pi,sp*180/pi,is,jf,dg(is,1),dg(is,2),dg(is,3),...
  10-max(vm),iv,min(z.Voltage_margin_V),min(z.Endpoint_margin_deg),ie,'VariableNames', ...
  {'Stored_objective_rad','Observed_objective_rad','Observed_objective_deg','Fine_grid_peak_deg','Sampled_worst_case','Fine_worst_case','Length_factor','Mass_factor','Stiffness_factor','Sampled_voltage_margin_V','Sampled_voltage_case','Fine_voltage_margin_V','Endpoint_margin_deg','Endpoint_case'});
writetable(audit,fullfile(out,'fir_design_audit.csv'));
% Check that the metrics calculated from the saved baseline match the original export.
legacy=caseTbl(caseTbl.Case<=75 & ismember(caseTbl.Method,names(1:5)),:);
assert(max(abs(legacy.NRMSE-D.Tresults.Angle_NRMSE))<1e-10);
assert(max(abs(legacy.Peak_flexure_deg-D.Tresults.Beta_peak_deg))<1e-10);
assert(isequal(legacy.Instant_pass,double(D.Tresults.Deadline_pass_count)));
assert(max(abs(legacy.Flexure_RMS_deg-D.Tresults.Beta_RMS_deg))<1e-10);
assert(max(abs(legacy.Peak_voltage_V-D.Tresults.Voltage_peak_V))<1e-10);
assert(max(abs(legacy.Peak_rate_V_s-D.Tresults.Voltage_rate_peak_V_s))<1e-9);
writetable(table(lag(:),w(:),'VariableNames',{'Delay_s','Nominal_FIR_weight'}),fullfile(out,'nominal_fir_weights.csv'));
writetable(table(zdelay(:),zw(:),'VariableNames',{'Delay_s','Closed_loop_ZVD_weight'}),fullfile(out,'closed_loop_zvd_weights.csv'));
writeInputs(out,D,S,Ks,w,lag,zw,zdelay);
writeManuscriptTables(out,T,motion,swe,names);
commands=[D.commands newCmd];
save(fullfile(out,'round2_numerical_results.mat'),'responses','commands','names','M','Gs','w','obj','lpflag','pole','zw','zdelay','Ks','cand','caseTbl','motion','T','audit','-v7');
plots(out,t,targets,ends,deadlines,dwell,n,names,responses,T);
fprintf('Revision outputs written to %s\n',out);
end

function [Ks,cand]=fixedHinf()
% Full precision realization and recorded design search used for the manuscript.
A=[-0.14219579721222045 4.4386737801460369e-27 -8.1014219813815389e-27 -1.2784193683475846e-28 -1.1342180136236949e-27 -7.7802190978551716e-29; ...
    0.0053043752653315649 -609.41089237966253 127.99855815708132 -2.5962954478542298e-05 -0.00023688919909091539 -1.5951308006870477e-05; ...
    0.025254236719845943 -0.0015849374565873862 -0.0068646429702622731 0.99987638985450045 -0.0011278342143858254 -7.5944496427758008e-05; ...
    375521.82924010284 -3305.3853349055644 -106337.85128407464 -1980.1726188737994 -16226.513521388111 -1153.0022568887316; ...
    5.2189787036075823e-10 -3.2753929187224069e-11 -1.4186303023680226e-10 -2.5544969902836529e-12 -2.330754562654165e-11 0.99999999999843059; ...
    -375521.82924009732 3305.3853349051642 106337.85128407314 1980.1726188737721 15884.408258229969 1153.0022568887152];
B=[2;-1.4963833347836403e-05;-7.1243109875388744e-05;-2.0867667318666502e-11;-1.4722926576690747e-12;4.722838875133096e-12];
C=[6083.0447379012476 -53.543643278789986 -1722.557402328069 -31.227522746498156 -272.97616987908657 -18.677381087933433];
D=0;
Ks=ss(A,B,C,D);
opts=[0.35 0.05 0.993135782747029 0.897968377455737 2.35260727699512 1.27579252166966 0.0757862423875529; ...
    0.35 0.1 1.1392041199974 1.02852564600442 2.24900560019449 1.24236266138863 0.0863011305171111; ...
    0.35 0.2 1.38780388642002 1.25945515967888 2.00548961944404 1.17392445303033 0.102673502234523; ...
    0.5 0.05 1.18167919881901 1.07127897553918 2.5358026142763 1.32219483707871 0.0654536932636437; ...
    0.5 0.1 1.35949918359049 1.22802372163217 2.43677896645529 1.28857050603119 0.0748890372812978; ...
    0.5 0.2 1.67522959857291 1.5105590020249 2.21675440567799 1.22589020238518 0.0906436299974525; ...
    0.65 0.05 1.34565041680359 1.2239829072016 2.63095761729689 1.34589509262514 0.0591548041577945; ...
    0.65 0.1 1.57220868638738 1.42060374633658 2.54910850750869 1.31481823544624 0.0688547073189638; ...
    0.65 0.2 1.93741723348603 1.74685616853463 2.34692681504879 1.25583636377791 0.0836618005948041; ...
    0.8 0.05 1.50076720132873 1.36720816434438 2.68753665527292 1.35973458155032 0.0553041470813987; ...
    0.8 0.1 1.75488977927058 1.58734144249161 2.6108613072997 1.32898861529725 0.0644782996006789; ...
    0.8 0.2 2.16915648497345 1.95636164442703 2.42800638318381 1.27353417348044 0.0788090531377366];
cand=designTable(opts,1);
end

function [Ks,cand]=searchHinf(Q,n,d,r,t,M,targets,deadlines)
% Search on the 27 design cases only. Select the feasible candidate with the lowest worst flexure peak.
s=tf('s'); wd=M.wdModel_rad_s;
wt=.5*(s/(.3*wd)+.01)/(s/(30*wd)+1);
opts=[]; candidates={};
for wcFactor=[.35 .50 .65 .80]
 for wu=[.05 .10 .20]
  try
   wc=wcFactor*wd;
   [K,~,gam]=mixsyn(Q{n}(1,:),(s/2+wc)/(s+.02*wc),wu,wt);
   q=cell(27,1);
   for j=d,q{j}=sim(loop(Q{j},K),r,t,0);end
   [en,bp,v,~,rn]=scanDesign(q,t,r,targets,deadlines);
   opts(end+1,:)=[wcFactor wu gam en bp v rn]; candidates{end+1}=K;
  catch ex
   fprintf('Candidate %.2f %.2f skipped: %s\n',wcFactor,wu,ex.message);
   opts(end+1,:)=[wcFactor wu nan inf inf inf inf]; candidates{end+1}=[];
  end
 end
end
eligible=find(opts(:,4)<=.9 & opts(:,6)<=10);
if isempty(eligible)
 [best,sel]=min(opts(:,4)); assert(isfinite(best),'No stable H-infinity design was evaluated');
else
 [~,i]=min(opts(eligible,5));sel=eligible(i);
end
Ks=candidates{sel};
cand=designTable(opts,sel);
end

function cand=designTable(opts,sel)
cand=array2table(opts,'VariableNames',{'Crossover_factor','Wu','Gamma','Design_worst_endpoint_deg', ...
    'Design_worst_peak_deg','Design_worst_voltage_V','Design_mean_NRMSE'});
cand.Selected=(1:height(cand))'==sel;
end


function writeInputs(out,D,S,K,w,lag,zw,zdelay)
% Export fixed case factors and numerical realizations in readable formats.
M=D.meta;
writeFactors(M.designCases,1,'design_cases');
writeFactors(M.heldoutCases,28,'evaluation_cases');
stress=struct2table(S.scenarios(:));
stress=addvars(stress,(76:81)','Before',1,'NewVariableNames','Case');
writetable(stress,fullfile(out,'stress_cases.csv'));
p=M.pid;
q.plant_nominal=M.par;
q.motion_start_s=M.motionStarts_s;
q.targets_rad=M.targets_rad;
q.deadlines_s=M.deadlines_s;
q.endpoint_tolerance_rad=M.deadlineTolerance_rad;
q.sample_interval_s=M.dt;
q.pidf=struct('Kp',p.Kp,'Ki',p.Ki,'Kd',p.Kd,'Tf_s',p.Tf);
q.hinf_original=realization(M.hinf);
q.hinf_alternative=realization(K);
q.zvd_plant=D.Fs{2};
q.iisc=D.Fs{3};
q.iisc.low_pass_num=15;
q.iisc.low_pass_den=[1 15];
q.fir_scenario=D.Fs{4};
q.fir_nominal=struct('a',w,'d',lag);
q.zvd_closed_loop=struct('a',zw,'d',zdelay);
q.matlab_version=version;
[f,msg]=fopen(fullfile(out,'fixed_realizations.json'),'wt');
assert(f~=-1,msg);
cleanup=onCleanup(@() fclose(f));
fprintf(f,'%s',jsonencode(q,'PrettyPrint',true));
    function writeFactors(factors,first,stem)
        caseId=(first:first+size(factors,1)-1)';
        T=array2table([caseId factors],'VariableNames', ...
            {'Case','Length_factor','Mass_factor','Stiffness_factor'});
        writetable(T,fullfile(out,stem+".csv"));
    end
end

function q=realization(K)
[A,B,C,D]=ssdata(K);
q=struct('A',A,'B',B,'C',C,'D',D);
end

function writeManuscriptTables(out,T,motion,swe,names)
% Select the manuscript rows from the complete numerical exports.
take=@(set,method) T(strcmp(T.Set,set) & strcmp(T.Method,method),:);
rows=cell(0,1);
for set=["Nominal","Design","Evaluation"]
    for k=[1 6 7 8 4]
        rows{end+1}=take(set,names(k));
    end
end
R=vertcat(rows{:});
writetable(R(:,{'Set','Method','Mean_NRMSE','Mean_flexure_RMS_deg', ...
    'Mean_peak_flexure_deg','Worst_peak_flexure_deg'}),fullfile(out,'table12.csv'));
R=cell(8,1);
for k=1:8
    q=take("Evaluation",names(k));
    v=motion(strcmp(motion.Set,"Evaluation") & strcmp(motion.Method,names(k)),:);
    R{k}=table(names(k),q.Instant_motion_passes,q.Dwell_motion_passes,q.Dwell_all_motion_cases, ...
        max(v.Peak_beta_after_original_ref_deg),max(v.Peak_beta_after_deadline_deg), ...
        'VariableNames',{'Method','Endpoint_passes','Dwell_passes','All_dwell_cases', ...
        'Worst_peak_after_reference_deg','Worst_peak_after_deadline_deg'});
end
writetable(vertcat(R{:}),fullfile(out,'table13.csv'));
R=cell(10,1);
i=0;
for set=["Evaluation","Stress"]
    for k=1:5
        i=i+1;
        v=motion(strcmp(motion.Set,set) & strcmp(motion.Method,names(k)),:);
        lo=zeros(1,3); hi=lo; passes=lo;
        for m=1:3
            em=v.Instant_error_deg(v.Motion==m);
            lo(m)=min(em); hi(m)=max(em); passes(m)=sum(em<=.9);
        end
        q=take(set,names(k));
        R{i}=array2table([lo(1) hi(1) passes(1) lo(2) hi(2) passes(2) lo(3) hi(3) passes(3) ...
            q.Instant_all_motion_cases q.Cases min(v.Instant_margin_deg)],'VariableNames', ...
            {'M1_min_deg','M1_max_deg','M1_passes','M2_min_deg','M2_max_deg','M2_passes', ...
            'M3_min_deg','M3_max_deg','M3_passes','All_endpoint_cases','Cases','Min_margin_deg'});
        R{i}=addvars(R{i},set,names(k),'Before',1,'NewVariableNames',{'Set','Method'});
    end
end
writetable(vertcat(R{:}),fullfile(out,'table14.csv'));
settings=[.70 .90 .025;.90 .90 .025;1.10 .90 .025;.90 .45 .025; ...
    .90 1.35 .025;.90 .90 .010;.90 .90 .050];
R=zeros(7,6);
methods=[7 4 3];
for i=1:7
    for j=1:3
        vi=find(strcmp(string(swe(:,1)),"Evaluation") & strcmp(string(swe(:,2)),names(methods(j))));
        values=cell2mat(swe(vi,3:7));
        selected=all(values(:,1:3)==settings(i,:),2);
        R(i,2*j-1:2*j)=values(selected,4:5);
    end
end
writetable(array2table([settings R],'VariableNames',{'Allowance_s','Hub_tolerance_deg', ...
    'Flexure_tolerance_deg','Quintic_motion_passes','Quintic_all_cases','Scenario_FIR_motion_passes', ...
    'Scenario_FIR_all_cases','iISC_motion_passes','iISC_all_cases'}),fullfile(out,'table15.csv'));
R=vertcat(take("Evaluation",names(2)),take("Evaluation",names(9)), ...
    take("Evaluation",names(5)),take("Evaluation",names(10)));
writetable(R(:,{'Method','Mean_NRMSE','Mean_flexure_RMS_deg','Mean_peak_flexure_deg', ...
    'Worst_peak_flexure_deg','Worst_peak_voltage_V','Worst_instant_error_deg','Instant_motion_passes'}), ...
    fullfile(out,'table16.csv'));
end

function P=plant(q)
kv=q.etag*q.kg*q.etam*q.kt/q.Rm; b=q.bs+kv*q.kg*q.km;
A=[0 1 0 0;0 -b/q.Js q.kl/q.Js 0;0 0 0 1;0 b/q.Js -q.kl*(1/q.Js+1/q.Jl) 0];
P=ss(A,[0;kv/q.Js;0;-kv/q.Js],[1 0 0 0;0 0 1 0],[0;0]);
end
function T=loop(P,K)
[A,B,C,~]=ssdata(P);[Ak,Bk,Ck,Dk]=ssdata(ss(K));c=C(1,:);
T=ss([A-B*Dk*c B*Ck;-Bk*c Ak],[B*Dk;Bk], ...
 [C zeros(2,size(Ak,1));-Dk*c Ck],[0;0;Dk]);
end
function y=sim(sys,u,t,b0)
if isstable(sys)
 x=zeros(size(sys.A,1),1);x(3)=b0;
 y=lsim(sys,u,t,x);
else
 y=nan(numel(t),3);
end
end
function y=ref(t,a,targets,dur)
y=zeros(size(t)); q=diff([0 targets]);
for k=1:numel(a)
 x=min(1,max(0,(t-a(k))/dur)); y=y+q(k)*x.^3.*(10+x.*(-15+6*x));
end
end
function y=shape(t,r,lag,w)
y=zeros(size(r));
for k=1:numel(lag),y=y+w(k)*interp1(t,r,t-lag(k),'linear',0);end
end
function [w,obj,flag]=designNominal(y,t,lag,targets,deadlines)
ns=numel(lag); B=zeros(numel(t),ns,3);
for k=1:ns
 ix=round(lag(k)/(t(2)-t(1)));B(ix+1:end,k,:)=y(1:end-ix,:);
end
bet=B(1:5:end,:,2); volt=B(1:5:end,:,3);
th=B(round(deadlines/(t(2)-t(1)))+1,:,1);
z=zeros(size(bet,1),1); tol=.02*max(abs(targets));
A=[bet z-1;-bet z-1;volt z;-volt z;th zeros(3,1);-th zeros(3,1)];
b=[z;z;z+10;z+10;targets(:)+tol;-targets(:)+tol];
opt=optimoptions('linprog','Display','none','ConstraintTolerance',1e-8,'OptimalityTolerance',1e-8);
[x,obj,flag]=linprog([zeros(ns,1);1],A,b,[ones(1,ns) 0],1,zeros(ns+1,1),[],opt);
assert(flag>0,'Nominal FIR optimization did not converge');w=x(1:ns)';
assert(abs(sum(w)-1)<1e-8 && min(w)>-1e-8);
end
function [ep,bp,v,ok,nr]=scanDesign(q,t,r,targets,deadlines)
bp=0; ep=0; v=0; ok=true; nr=zeros(numel(q),1); ix=round(deadlines/(t(2)-t(1)))+1; w=t<=7;
for j=1:numel(q)
 y=q{j};
 if any(~isfinite(y(:))),ep=inf;bp=inf;v=inf;nr=inf;ok=false;return;end
 ep=max(ep,max(abs(y(ix,1)-targets(:)))*180/pi); bp=max(bp,max(abs(y(:,2)))*180/pi);v=max(v,max(abs(y(:,3))));
 nr(j)=sqrt(mean((y(w,1)-r(w)).^2))/max(abs(r));
end
nr=mean(nr);
end
function plots(out,t,tg,ends,dl,dwell,n,names,Y,T)
set(groot,'defaultAxesFontSize',12);
f=figure('Visible','off','Color','w','Position',[100 100 1200 680]);tiledlayout(1,2);
sel=[1 6 7 8 4]; colors=lines(numel(sel));
for u=1:2
 ax=nexttile; hold on; grid on;
 groups=["Design","Evaluation"]; q=T(T.Set==groups(u),:);
 for k=1:numel(sel)
  z=q(q.Method==names(sel(k)),:);
  plot(z.Mean_NRMSE,z.Worst_peak_flexure_deg,'o','Color',colors(k,:),'MarkerFaceColor',colors(k,:),...
    'MarkerSize',8,'DisplayName',names(sel(k)));
 end
 xlabel('Mean tracking NRMSE');ylabel('Worst peak flexure (deg)');
 if u==1,title('27 design cases');else,title('48 separate evaluation cases');legend('Location','best');end
end
export(f,out,'duration_and_FIR_tradeoff');
f=figure('Visible','off','Color','w','Position',[100 100 1200 910]);tl=tiledlayout(3,2,'TileSpacing','compact');
s=[1 4 7 5 10]; colors=lines(numel(s));
for m=1:3
 for j=1:2
  ax=nexttile; hold on; grid on; xlim([ends(m)-.08 dl(m)+dwell+.06]);
  for k=1:numel(s)
   y=Y{n,s(k)}; z=y(:,j)*180/pi;
   if j==1,z=z-tg(m)*180/pi;end
   plot(t,z,'Color',colors(k,:),'LineWidth',1.3,'DisplayName',names(s(k)));
  end
  xline(ends(m),'k--','HandleVisibility','off');xline(dl(m),'k-','HandleVisibility','off');
  xline(dl(m)+dwell,'k:','HandleVisibility','off');
  if j==1
   yline(.9,'k:','HandleVisibility','off');yline(-.9,'k:','HandleVisibility','off');
   ylabel('Hub error (deg)');
   if m==1,legend('Location','best','FontSize',8);end
  else
   yline(.025,'k:','HandleVisibility','off');yline(-.025,'k:','HandleVisibility','off');
   ylabel('Flexure (deg)');
  end
  title(sprintf('Motion %d',m));if m==3,xlabel('Time (s)');end
 end
end
title(tl,'Reference completion (dashed), deadline (solid), dwell end (dotted)');
export(f,out,'nominal_residual_windows');
end
function export(f,out,name)
exportgraphics(f,fullfile(out,name+".png"),'Resolution',240);
exportgraphics(f,fullfile(out,name+".pdf"),'ContentType','vector');close(f);
end



