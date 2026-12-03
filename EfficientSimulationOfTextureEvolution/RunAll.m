function RunAll(varargin)
% run the simulations behind the figures of the paper
%
% Syntax
%   RunAll                        % everything, in the order of the paper
%   RunAll list                   % print the table, run nothing
%   RunAll list sampling          % print what would be run, run nothing
%   RunAll sampling               % one group: sampling / plasticity / appendix
%   RunAll MgSampling Deformation % individual simulations, in the given order
%   RunAll -Deformation           % everything except one
%   RunAll plasticity stop        % stop at the first error
%   RunAll all nolog              % do not write <directory>/run.log
%
% Every script is run from its own directory in a workspace of its own;
% working directory and maxSO3Bandwidth are restored afterwards. The default
% order satisfies the dependencies: PlasticityMg and Deformation need the
% samples of MgSampling, Deformation also the reference of PlasticityMg.
% Start MTEX first, headless with -softwareopengl (otherwise the PNGs are black):
%
%   matlab -softwareopengl -batch "addpath('~/Dokumente/mtex'); startup_mtex; cd('EfficientSimulationOfTextureEvolution'); RunAll"

% key                directory                    script                       group         figures cost
spec = { ...
  'MgSampling',      'OptimalSampling_Magnesium', 'OptimalSamplingMagnesium',  'sampling',   '1, 2', 'hours'
  'DubnaSampling',   'OptimalSampling_Dubna',     'OptimalSamplingDubna',      'sampling',   '3, 4', 'hours'
  'PFSampling',      'OptimalSampling_S2',        'OptimalSamplingPoleFigure', 'sampling',   '5, 6', 'hours'
  'PlasticityMg',    'PlasticityMagnesium',       'PlasticityMagnesium',       'plasticity', '8-10', 'hours'
  'PlasticityOl',    'PlasticityOlivine',         'PlasticityOlivine',         'plasticity', '7',    'hours'
  'Deformation',     'OptimalSampling_Magnesium', 'ErrorAfterDeformation',     'plasticity', '11',   'very long'
  'DirichletKernel', 'DiscrepancyVsL2',           'DirichletKernel',           'appendix',   '15',   'seconds'
  'DiscrepancyVsL2', 'DiscrepancyVsL2',           'DiscrepancyVsL2',           'appendix',   '12',   'hours'
  };

here = fileparts(mfilename('fullpath'));

args = cellfun(@(s) char(string(s)),varargin,'UniformOutput',false);
isFlag = ismember(lower(args),{'list','stop','nolog'});
opt = lower(args(isFlag));
keys = args(~isFlag);
if isempty(keys), keys = {'all'}; end
selected = select(spec,keys);

if any(strcmp(opt,'list'))
  printTable(spec(selected,:));
  return
end

assert(~isempty(which('crystalSymmetry')),'RunAll:mtex', ...
  'MTEX is not started. Run  addpath(''~/Dokumente/mtex''), startup_mtex  first.');

stopOnError = any(strcmp(opt,'stop'));
writeLog = ~any(strcmp(opt,'nolog'));

oldDir = pwd;
oldBW  = getMTEXpref('maxSO3Bandwidth');
cleanup = onCleanup(@() restore(oldDir,oldBW));

n = numel(selected);
status  = strings(n,1);
elapsed = zeros(n,1);
for i = 1:n
  row = spec(selected(i),:);
  d = fullfile(here,row{2});
  fprintf('\n%s\n[%d/%d] %s  ->  %s/%s.m  (figure %s, %s)\n%s\n', ...
    repmat('=',1,78),i,n,row{1},row{2},row{3},row{5},row{6},repmat('=',1,78))

  logFile = '';
  if writeLog, logFile = fullfile(d,'run.log'); end

  timer = tic;
  try
    runOne(d,row{3},logFile);
    status(i) = "ok";
  catch err
    status(i) = "FAILED";
    fprintf(2,'\n%s failed:\n%s\n',row{1},getReport(err,'basic'));
    if stopOnError
      elapsed(i) = toc(timer);
      report(spec,selected(1:i),status(1:i),elapsed(1:i));
      rethrow(err)
    end
  end
  elapsed(i) = toc(timer);

  restore(oldDir,oldBW);
  close all
  fprintf('\n[%d/%d] %s %s after %s\n',i,n,row{1},status(i),hms(elapsed(i)))
end

report(spec,selected,status,elapsed);

end


function runOne(d,script,logFile)
% the scripts begin with clear, so they get this function's workspace

cd(d)
if ~isempty(logFile)
  diary(logFile)   % closed again by restore
  fprintf('\n%s  %s\n',repmat('-',1,60),char(datetime('now')));
end
run([script '.m'])

end


function restore(oldDir,oldBW)

cd(oldDir)
setMTEXpref('maxSO3Bandwidth',oldBW)
if strcmp(get(0,'Diary'),'on'), diary('off'), end

end


function selected = select(spec,keys)
% keys, groups, all and -exclusions -> row indices, in the given order

if all(startsWith(keys,'-')), keys = [{'all'},keys]; end

selected = [];
for k = 1:numel(keys)
  key = keys{k};
  drop = startsWith(key,'-');
  if drop, key = key(2:end); end

  if strcmpi(key,'all')
    rows = (1:size(spec,1))';
  else
    rows = find(strcmpi(spec(:,4),key) | strcmpi(spec(:,1),key));
  end
  assert(~isempty(rows),'RunAll:key','unknown key ''%s'', see RunAll list.',key);

  if drop
    selected = selected(~ismember(selected,rows));
  else
    selected = [selected; rows(~ismember(rows,selected))]; %#ok<AGROW>
  end
end
assert(~isempty(selected),'RunAll:key','the keys leave nothing to run.');

end


function printTable(spec)

fprintf('\n%-22s %-34s %-11s %-8s %s\n','key','script','group','figure','cost');
fprintf('%s\n',repmat('-',1,92));
for i = 1:size(spec,1)
  fprintf('%-22s %-34s %-11s %-8s %s\n', ...
    spec{i,1},[spec{i,3} '.m'],spec{i,4},spec{i,5},spec{i,6});
end

end


function report(spec,selected,status,elapsed)

fprintf('\n%s\nRunAll summary\n%s\n',repmat('=',1,78),repmat('=',1,78));
for i = 1:numel(selected)
  fprintf('  %-22s %-8s %s\n',spec{selected(i),1},status(i),hms(elapsed(i)));
end
fprintf('  %-22s %-8s %s\n','total',sprintf('%d/%d ok', ...
  sum(status=="ok"),numel(status)),hms(sum(elapsed)));

end


function s = hms(sec)

s = char(duration(0,0,sec,'Format','hh:mm:ss'));

end
