clear; clc;

rootDir = pwd;
subj = 'S02';
nRuns = 4;

mask_file = 'Non_p_corrected_motor_cluster.nii';

run_files = {
    'rNORDIC_Run_1_trimmed.nii'
    'rNORDIC_Run_2_trimmed.nii'
    'rNORDIC_Run_3_trimmed.nii'
    'rNORDIC_Run_4_trimmed.nii'
};

load(fullfile(rootDir, 'SPM (2).mat'));

Vm = spm_vol(fullfile(rootDir, mask_file));
cluster = spm_read_vols(Vm);

T = cell(nRuns,1);

for r = 1:nRuns
    V = spm_vol(fullfile(rootDir, run_files{r}));
    T{r} = nan(numel(V),1);
    for i = 1:numel(V)
        vol = spm_read_vols(V(i));
        vals = vol(cluster > 0);
        T{r}(i) = mean(vals(~isnan(vals)));
    end
end

task_only_extRealign = cell(nRuns,1);
ts_clean_extRealign  = cell(nRuns,1);
ts_clean_fiach       = cell(nRuns,1);
ts_clean_compcor     = cell(nRuns,1);
ts_clean_spmRealign  = cell(nRuns,1);

for r = 1:nRuns
    y = T{r};
    y = y(:);

    rows = SPM.Sess(r).row;

    task_cols     = SPM.Sess(r).col(1:4);
    ortho_cols    = SPM.Sess(r).col(5);
    compcor_cols  = SPM.Sess(r).col(6:8);
    realign_cols  = SPM.Sess(r).col(9:14);
    baseline_col  = SPM.Sess(r).col(15);

    Xtask       = SPM.xX.X(rows, task_cols);
    Xortho      = SPM.xX.X(rows, ortho_cols);
    Xcompcor    = SPM.xX.X(rows, compcor_cols);
    XspmRealign = SPM.xX.X(rows, realign_cols);
    Xbase       = SPM.xX.X(rows, baseline_col);

    X0 = ones(numel(y),1);

    motFile = fullfile(rootDir, sprintf('rp_NORDIC_Run_%d_trimmed.txt', r));
    extMotion = load(motFile);

    pcFile = fullfile(rootDir, sprintf('noisyPCs_rNORDIC_Run_%d_trimmed_%s.tsv', r, subj));
    PCs = readmatrix(pcFile, 'FileType', 'text');

    if any(isnan(PCs(:)))
        PCs = PCs(:, all(~isnan(PCs),1));
    end

    assert(numel(y) == size(Xtask,1), 'Run %d: y and Xtask row mismatch', r);
    assert(numel(y) == size(Xortho,1), 'Run %d: y and Xortho row mismatch', r);
    assert(numel(y) == size(Xcompcor,1), 'Run %d: y and Xcompcor row mismatch', r);
    assert(numel(y) == size(XspmRealign,1), 'Run %d: y and XspmRealign row mismatch', r);
    assert(numel(y) == size(Xbase,1), 'Run %d: y and Xbase row mismatch', r);
    assert(numel(y) == size(extMotion,1), 'Run %d: y and extMotion row mismatch', r);
    assert(numel(y) == size(PCs,1), 'Run %d: y and PCs row mismatch', r);

    X1 = [X0 Xtask extMotion];
    b1 = pinv(X1) * y;

    nTask = size(Xtask,2);
    nExtMotion = size(extMotion,2);

    beta_task_1 = b1(2:1+nTask);
    beta_extMotion = b1(2+nTask:1+nTask+nExtMotion);

    task_only_extRealign{r} = Xtask * beta_task_1;
    ts_clean_extRealign{r} = y - extMotion * beta_extMotion;

    X2 = [X0 Xtask PCs];
    b2 = pinv(X2) * y;

    nPC = size(PCs,2);
    beta_pc = b2(2+nTask:1+nTask+nPC);

    ts_clean_fiach{r} = y - PCs * beta_pc;

    X34 = [Xtask Xortho Xcompcor XspmRealign Xbase];
    b34 = pinv(X34) * y;

    nOrtho = size(Xortho,2);
    nCompcor = size(Xcompcor,2);
    nSpmRealign = size(XspmRealign,2);

    compcor_start = nTask + nOrtho + 1;
    compcor_end   = nTask + nOrtho + nCompcor;

    realign_start = compcor_end + 1;
    realign_end   = compcor_end + nSpmRealign;

    beta_compcor = b34(compcor_start:compcor_end);
    beta_spmRealign = b34(realign_start:realign_end);

    ts_clean_compcor{r} = y - Xcompcor * beta_compcor;
    ts_clean_spmRealign{r} = y - XspmRealign * beta_spmRealign;
end

for r = 1:nRuns
    raw = T{r};

    fig = figure;

    subplot(5,1,1);
    plot(raw, 'k', 'LineWidth', 1.2); hold on;
    plot(task_only_extRealign{r}, 'r', 'LineWidth', 1.2);
    legend('Raw', 'Task only');
    title(sprintf('Run %d: raw vs task only', r));
    ylabel('Signal');
    box off;

    subplot(5,1,2);
    plot(raw, 'k', 'LineWidth', 1.2); hold on;
    plot(ts_clean_extRealign{r}, 'r', 'LineWidth', 1.2);
    legend('Raw', 'External realignment clean');
    title(sprintf('Run %d: raw vs external realignment clean', r));
    ylabel('Signal');
    box off;

    subplot(5,1,3);
    plot(raw, 'k', 'LineWidth', 1.2); hold on;
    plot(ts_clean_fiach{r}, 'b', 'LineWidth', 1.2);
    legend('Raw', 'FIACH clean');
    title(sprintf('Run %d: raw vs FIACH clean', r));
    ylabel('Signal');
    box off;

    subplot(5,1,4);
    plot(raw, 'k', 'LineWidth', 1.2); hold on;
    plot(ts_clean_compcor{r}, 'm', 'LineWidth', 1.2);
    legend('Raw', 'CompCor clean');
    title(sprintf('Run %d: raw vs CompCor clean', r));
    ylabel('Signal');
    box off;

    subplot(5,1,5);
    plot(raw, 'k', 'LineWidth', 1.2); hold on;
    plot(ts_clean_spmRealign{r}, 'g', 'LineWidth', 1.2);
    legend('Raw', 'SPM realignment clean');
    title(sprintf('Run %d: raw vs SPM realignment clean', r));
    xlabel('Volume');
    ylabel('Signal');
    box off;

    saveas(fig, fullfile(rootDir, sprintf('compare_5signals_%s_Run_%d.png', subj, r)));
end

fprintf('\nAll runs finished successfully.\n');