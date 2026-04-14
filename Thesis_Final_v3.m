% ═══════════════════════════════════════════════════════════════════════
% master_pipeline.m
% PURPOSE: Master analysis pipeline for vibration-EMG thesis
% AUTHOR: Philip Iacono, Eran Ittah, Vinay Ashok Kumar
% DATE: January 2026
% ═══════════════════════════════════════════════════════════════════════
function Thesis_Final_v3()
% =========================================================================
% FILE: Thesis_Final_v3.m
% GOAL: Final thesis figures.
% - Phasic: Shows full 20s rhythm.
% - Tonic: Shows 3 clenches.
% - Stats: Exact P-values.
% =========================================================================
clc; close all;
addpath(genpath(pwd));
%% 1. SETTINGS
% --- ANALYSIS MODE ---
analysisMode = "phasic"; % <--- CHANGE THIS to "phasic" or "tonic"
% --- BASIC PARAMS ---
channel = 1; % 1 = Masseter, 2 = SCM
muscle = "Masseter"; % "Masseter" or "SCM"
filePattern = "p%d_Session%d_Shimmer_BE53_Calibrated_PC.csv";
fs = 1024;
fGrid = (5:1:105)';
%maleIDs = [2 3 4 5 6 7 8 12 18 21 23];
%femaleIDs = [1 9 10 11 13 14 17 19 20 22]
% --- PARTICIPANTS ---
maleIDs = [2 3 4 5 6 7 8 12 18 21 23];
femaleIDs = [1 9 10 11 13 14 17 19 20 22];
exclude = [15 16];
if channel==2, exclude=[exclude, 12, 20]; end
participants = sort(setdiff([maleIDs, femaleIDs], exclude));
% --- METADATA ---
nTotal = numel(participants);
nMales = numel(intersect(participants, maleIDs));
nFemales = numel(intersect(participants, femaleIDs));
metaString = sprintf('N=%d (Male=%d, Female=%d)', nTotal, nMales, nFemales);
fprintf('Generating %s Figures for %s (N=%d)...\n', upper(analysisMode), muscle, nTotal);
%% 2. DATA LOADING
if strcmpi(analysisMode, "tonic")
sess = [1 2 4 6];
else
sess = [1 3 5 7];
end
PSD_interp.before = nan(length(fGrid), nTotal);
PSD_interp.after = nan(length(fGrid), nTotal);
PSD_interp.after60= nan(length(fGrid), nTotal);
AUC_vals = zeros(nTotal, 3);
EnvStore.before = cell(nTotal,1); EnvStore.after = cell(nTotal,1); EnvStore.after60 = cell(nTotal,1);
for k = 1:nTotal
p = participants(k);
% Path check
pf = op_locate_participant_folder(p);
files = {fullfile(pf, sprintf(filePattern, p, sess(1))), ...
fullfile(pf, sprintf(filePattern, p, sess(2))), ...
fullfile(pf, sprintf(filePattern, p, sess(3))), ...
fullfile(pf, sprintf(filePattern, p, sess(4)))};
[~, bEnv, bPSD, bF, ~, aEnv, aPSD, aF, ~, sEnv, sPSD, sF] = ...
op_load_preprocess_subject(files{1}, files{2}, files{3}, files{4}, ...
channel, fs, 5, 105, 2, 4, 10);
EnvStore.before{k} = bEnv; EnvStore.after{k} = aEnv; EnvStore.after60{k} = sEnv;
if ~isempty(bPSD), PSD_interp.before(:,k) = interp1(bF, bPSD, fGrid, 'linear', NaN); end
if ~isempty(aPSD), PSD_interp.after(:,k) = interp1(aF, aPSD, fGrid, 'linear', NaN); end
if ~isempty(sPSD), PSD_interp.after60(:,k)= interp1(sF, sPSD, fGrid, 'linear', NaN); end
maskB = bF>=5 & bF<=105; AUC_vals(k,1) = trapz(bF(maskB), bPSD(maskB));
maskA = aF>=5 & aF<=105; AUC_vals(k,2) = trapz(aF(maskA), aPSD(maskA));
maskS = sF>=5 & sF<=105; AUC_vals(k,3) = trapz(sF(maskS), sPSD(maskS));
end
%% 3. STATISTICS
[~, p_BA] = ttest(AUC_vals(:,1), AUC_vals(:,2));
[~, p_BA60] = ttest(AUC_vals(:,1), AUC_vals(:,3));
[~, p_AA60] = ttest(AUC_vals(:,2), AUC_vals(:,3));
%% 4. FIGURE 1: LINEAR ENVELOPES (Tonic=3 Panel, Phasic=20s Rhythm)
fprintf('Plotting 1: Linear Envelopes (%s mode)...\n', analysisMode);
if strcmpi(analysisMode, "tonic")
% --- TONIC: 3 CLENCHES ---
try
W = op_collect_onset_windows(EnvStore, fs, 4, 6, 4, 4, 3, 2.0);
op_plot_envelopes(W, fs, 4, muscle);
sgtitle({[char(muscle) ' Linear Envelopes (Tonic)'], metaString}, 'FontSize', 12, 'FontWeight', 'bold');
catch
warning('Tonic envelope helper failed.');
end
else
% --- PHASIC: 20s RHYTHM ---
figure('Name', 'Thesis - Phasic Rhythm', 'Color', 'w', 'Position', [50 50 1200 500]);
hold on; grid on; box on;
% Use 20 seconds as requested
tMax = 20;
samps = round(tMax * fs);
tVec = (0:samps-1) / fs;
matB = get_first_N_seconds(EnvStore.before, nTotal, samps);
matA = get_first_N_seconds(EnvStore.after, nTotal, samps);
matS = get_first_N_seconds(EnvStore.after60, nTotal, samps);
% Smooth slightly (Span 50 = ~0.05s) to clean up noise
muB = smooth(mean(matB, 2, 'omitnan'), 50);
muA = smooth(mean(matA, 2, 'omitnan'), 50);
muS = smooth(mean(matS, 2, 'omitnan'), 50);
plot(tVec, muB, 'Color', [0 0.447 0.741], 'LineWidth', 2);
plot(tVec, muA, 'Color', [0.85 0.325 0.098], 'LineWidth', 2);
plot(tVec, muS, 'Color', [0.466 0.674 0.188], 'LineWidth', 2);
xlabel('Time (s)', 'FontSize', 12);
ylabel('Amplitude (%MVC)', 'FontSize', 12);
title({[char(muscle) ' Chewing Rhythm (20 Cycles)'], metaString}, 'Interpreter', 'none', 'FontSize', 14);
legend({'Before', 'After', 'After 60'}, 'Location', 'northeast', 'FontSize', 10);
xlim([0 20]); % Strict 20s window
end
%% 5. FIGURE 2: PSD PLOTS
fprintf('Plotting 2: PSDs...\n');
all_means = [mean(PSD_interp.before,2,'omitnan'), mean(PSD_interp.after,2,'omitnan'), mean(PSD_interp.after60,2,'omitnan')];
all_sems = [std(PSD_interp.before,0,2,'omitnan'), std(PSD_interp.after,0,2,'omitnan'), std(PSD_interp.after60,0,2,'omitnan')] ./ sqrt(nTotal);
globalMaxY = max(all_means(:) + all_sems(:)) * 1.1;
figure('Name', 'Thesis - Group PSD', 'Color', 'w', 'Position', [100 100 1400 500]);
zones = {'before', 'after', 'after60'};
titles = {'Before', 'After', 'After 60'};
colors = {[0 0.447 0.741], [0.85 0.325 0.098], [0.466 0.674 0.188]};
for i = 1:3
subplot(1,3,i); hold on; grid on; box on;
dataMat = PSD_interp.(zones{i});
mu = mean(dataMat, 2, 'omitnan');
sem = std(dataMat, 0, 2, 'omitnan') ./ sqrt(nTotal);
x = fGrid;
lower_bound = max(0, mu - sem);
upper_bound = mu + sem;
fill([x; flipud(x)], [upper_bound; flipud(lower_bound)], colors{i}, 'FaceAlpha', 0.2, 'EdgeColor', 'none');
plot(x, mu, 'Color', colors{i}, 'LineWidth', 2);
xlim([5 105]); ylim([0 globalMaxY]);
xlabel('Frequency (Hz)');
if i==1, title(titles{i}, 'FontWeight', 'bold');
elseif i==2, title({titles{i}, sprintf('vs Before: p=%.4g', p_BA)}, 'FontWeight', 'bold');
elseif i==3, title({titles{i}, sprintf('vs Before: p=%.4g', p_BA60)}, 'FontWeight', 'bold');
end
end
sgtitle({[char(muscle) ' (' char(analysisMode) ') - Group PSD'], metaString}, 'FontSize', 14);
%% 6. FIGURE 3: AUC PLOT
fprintf('Plotting 3: AUC...\n');
figure('Name', 'Thesis - AUC', 'Color', 'w', 'Position', [100 100 900 700]);
hold on; grid on; box on;
x_base = [ones(nTotal,1); 2*ones(nTotal,1); 3*ones(nTotal,1)];
rng(42); jit = (rand(size(x_base)) - 0.5) * 0.15;
x_final = x_base + jit;
y_all = [AUC_vals(:,1); AUC_vals(:,2); AUC_vals(:,3)];
plot(nan, nan, '-', 'Color', [0.7 0.7 0.7]);
for k = 1:nTotal, plot([1 2 3], AUC_vals(k,:), '-', 'Color', [0.8 0.8 0.8, 0.4]); end
scatter(nan, nan, 30, 'k', 'filled');
scatter(x_final(1:nTotal), y_all(1:nTotal), 30, colors{1}, 'filled', 'MarkerFaceAlpha', 0.6);
scatter(x_final(nTotal+1:2*nTotal), y_all(nTotal+1:2*nTotal), 30, colors{2}, 'filled', 'MarkerFaceAlpha', 0.6);
scatter(x_final(2*nTotal+1:end), y_all(2*nTotal+1:end), 30, colors{3}, 'filled', 'MarkerFaceAlpha', 0.6);
means = mean(AUC_vals, 1, 'omitnan');
stds = std(AUC_vals, 0, 1, 'omitnan');
errorbar(1:3, means, stds, 'k', 'LineWidth', 2, 'CapSize', 10, 'Marker', 'o', 'MarkerFaceColor', 'k', 'MarkerSize', 8);
maxY = max(y_all(:));
offset = maxY * 0.05;
barY = maxY + offset;
line([1 2], [barY barY], 'Color', 'k', 'LineWidth', 1.5);
text(1.5, barY + offset/3, sprintf('p=%.4g', p_BA), 'HorizontalAlignment', 'center', 'FontSize', 11, 'FontWeight', 'bold');
barY2 = barY + offset * 2.5;
line([1 3], [barY2 barY2], 'Color', 'k', 'LineWidth', 1.5);
text(2, barY2 + offset/3, sprintf('p=%.4g', p_BA60), 'HorizontalAlignment', 'center', 'FontSize', 11, 'FontWeight', 'bold');
legend({'Individual Trend', 'Individual Participant', 'Group Mean \pm SD'}, 'Location', 'northeast');
xticks([1 2 3]); xticklabels({'Before', 'After', 'After 60'});
ylabel('Total Power (AUC)');
xlim([0.5 3.5]); ylim([0, barY2 * 1.1]);
title({[char(muscle) ' (' char(analysisMode) ') - Total Power'], metaString}, 'FontSize', 14);
%% 7. OUTPUT STATS
fprintf('\n================ STATISTICS (%s) ================\n', upper(analysisMode));
print_stats_row('Before vs After ', AUC_vals(:,1), AUC_vals(:,2), p_BA);
print_stats_row('Before vs After60 ', AUC_vals(:,1), AUC_vals(:,3), p_BA60);
print_stats_row('After vs After60 ', AUC_vals(:,2), AUC_vals(:,3), p_AA60);
fprintf('=================================================\n');
journal_stats_block(AUC_vals);
assignin('base', 'AUC_vals', AUC_vals); % <--- INSERT THIS LINE HERE
end % END MAIN FUNCTION
% --- LOCAL HELPER FUNCTIONS ---
function mat = get_first_N_seconds(cellData, N, S)
mat = nan(S, N);
for i=1:N
d = cellData{i};
if isempty(d), continue; end
% If data is shorter than requested S (20s), pad with NaNs
if length(d) < S
mat(1:length(d), i) = d;
else
mat(:, i) = d(1:S);
end
end
end
function print_stats_row(label, x, y, p)
diffs = y - x;
d = mean(diffs) / std(diffs);
fprintf('%s | P=%.5g | Cohen''s d=%.3f | Mean Diff=%.4f\n', label, p, d, mean(diffs));
end
% --- NEW HELPER FOR JOURNAL STATISTICS ---
function journal_stats_block(dataMat)
% dataMat is (N x 3) -> [Before, After, After60]
labels = ["Before", "After", "After 60"];
comparisons = [1, 2; 1, 3; 2, 3]; % 1=BA, 2=BA60, 3=AA60
compNames = ["Before vs After", "Before vs After60", "After vs After60"];
fprintf('\n\n=== JOURNAL READY STATISTICS (COPY THESE NUMBERS) ===\n');
% 1. Descriptive Stats (Mean +/- SD)
for i = 1:3
m = mean(dataMat(:,i), 'omitnan');
s = std(dataMat(:,i), 'omitnan');
fprintf('%s Mean ± SD: %.4f ± %.4f\n', labels(i), m, s);
end
fprintf('-----------------------------------------------------\n');
% 2. Pairwise Comparisons with T-values and CIs
for k = 1:size(comparisons, 1)
idx1 = comparisons(k,1);
idx2 = comparisons(k,2);
x = dataMat(:,idx1);
y = dataMat(:,idx2);
[~, p, ci, stats] = ttest(x, y);
md = mean(y - x, 'omitnan');
d = md / std(y - x, 'omitnan'); % Cohen's d
fprintf('COMPARISON: %s\n', compNames(k));
fprintf(' Mean Diff: %.4f\n', md);
fprintf(' 95%% CI: [%.4f, %.4f]\n', ci(1), ci(2));
fprintf(' t-value: t(%d) = %.4f\n', stats.df, stats.tstat);
fprintf(' p-value: %.5g\n', p);
fprintf(' Cohen''s d: %.3f\n', d);
fprintf('-----------------------------------------------------\n');
end
fprintf('=====================================================\n\n');
end