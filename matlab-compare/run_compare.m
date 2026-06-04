% run_compare.m
% Сравнение fec-cpp (C++) против тулбоксов MATLAB по трем кодам.
% C++ результаты читаются из cpp_*.csv (сгенерированы cpp_compare).
% Графики (ldpc/turbo/polar/all_compare.png) сохраняются рядом, в текущем каталоге.
function run_compare()
    outdir = '.';
    if ~exist(outdir,'dir'); mkdir(outdir); end

    ldpc_compare(outdir);
    turbo_compare(outdir);
    polar_compare(outdir);
    combined_plot(outdir);
    disp('DONE');
end

% ===== LDPC: та же матрица H, оба декодера - sum-product BP =====
function ldpc_compare(outdir)
    H = load_H('H_ldpc.txt');
    encCfg = ldpcEncoderConfig(H);
    decCfg = ldpcDecoderConfig(encCfg);
    N = encCfg.BlockLength; K = encCfg.NumInformationBits;
    R = K/N;
    ebn0 = 0:0.5:4;  frames = 2000;  rng(1);
    ber = zeros(size(ebn0));
    for p = 1:numel(ebn0)
        sigma = sqrt(0.5/10^((ebn0(p)+10*log10(R))/10));
        errs = 0; tot = 0;
        for f = 1:frames
            info = randi([0 1], K, 1);
            cw   = ldpcEncode(info, encCfg);
            llr  = chan_llr(cw, sigma);
            d    = ldpcDecode(llr, decCfg, 50, 'OutputFormat', 'whole');
            errs = errs + sum(d ~= cw); tot = tot + N;
        end
        ber(p) = errs/tot;
        fprintf('LDPC  Eb/N0=%.1f  BER=%.3e\n', ebn0(p), ber(p));
    end
    cpp = read_cpp('cpp_ldpc.csv');
    fig = figure('Position',[100 100 760 480]);
    semilogy(cpp(:,1), nz(cpp(:,2)), 'o-', 'LineWidth', 2, 'MarkerSize', 6); hold on;
    semilogy(ebn0,     nz(ber),      's--','LineWidth', 2, 'MarkerSize', 6);
    grid on; ylim([1e-5 1]); xlabel('Eb/N0, дБ'); ylabel('BER');
    legend('fec-cpp (C++), BP', 'MATLAB ldpcDecode, BP', 'Location','southwest');
    title(sprintf('LDPC (N=%d, K=%d, R=1/2) - одна и та же матрица H', N, K));
    exportgraphics(fig, fullfile(outdir,'ldpc_compare.png'), 'Resolution', 150);
    writematrix([ebn0(:) ber(:)], 'matlab_ldpc.csv');
end

% ===== Turbo: тот же trellis [7,5] и QPP K=256 =====
function turbo_compare(outdir)
    K = 256;
    trellis = poly2trellis(3,[7 5],7);
    idx = qpp_indices(K, 15, 32);
    tEnc = comm.TurboEncoder('TrellisStructure',trellis, ...
        'InterleaverIndicesSource','Property','InterleaverIndices',idx);
    tDec = comm.TurboDecoder('TrellisStructure',trellis, ...
        'InterleaverIndicesSource','Property','InterleaverIndices',idx, ...
        'NumIterations',8);
    nOut = numel(tEnc(zeros(K,1)));
    R = K/nOut;
    ebn0 = 0:0.5:3;  frames = 1500;  rng(2);
    ber = zeros(size(ebn0));
    for p = 1:numel(ebn0)
        sigma = sqrt(0.5/10^((ebn0(p)+10*log10(R))/10));
        errs = 0; tot = 0;
        for f = 1:frames
            info = randi([0 1], K, 1);
            cw   = tEnc(info);
            llr  = chan_llr(cw, sigma);     % +llr -> бит 0
            d    = tDec(-llr);              % comm-turbo: знак инвертирован
            errs = errs + sum(d ~= info); tot = tot + K;
        end
        ber(p) = errs/tot;
        fprintf('TURBO Eb/N0=%.1f  BER=%.3e\n', ebn0(p), ber(p));
    end
    cpp = read_cpp('cpp_turbo.csv');
    fig = figure('Position',[100 100 760 480]);
    semilogy(cpp(:,1), nz(cpp(:,2)), 'o-', 'LineWidth', 2, 'MarkerSize', 6); hold on;
    semilogy(ebn0,     nz(ber),      's--','LineWidth', 2, 'MarkerSize', 6);
    grid on; ylim([1e-5 1]); xlabel('Eb/N0, дБ'); ylabel('BER');
    legend('fec-cpp (C++), BCJR', 'MATLAB comm.TurboDecoder', 'Location','southwest');
    title('Турбо [7,5], K=256, R≈1/3, 8 итераций - один и тот же код');
    exportgraphics(fig, fullfile(outdir,'turbo_compare.png'), 'Resolution', 150);
    writematrix([ebn0(:) ber(:)], 'matlab_turbo.csv');
end

% ===== Polar: C++ плоский SC против 5G NR (CRC-aided SCL) =====
function polar_compare(outdir)
    E = 1024; A = 500; L = 8; nMax = 10; iIL = false; crcLen = 11;
    K = A + crcLen;  R = K/E;
    ebn0 = 0:0.5:4;  frames = 1500;  rng(3);
    ber = zeros(size(ebn0));
    for p = 1:numel(ebn0)
        sigma = sqrt(0.5/10^((ebn0(p)+10*log10(R))/10));
        errs = 0; tot = 0;
        for f = 1:frames
            msg  = randi([0 1], A, 1);
            msgc = nrCRCEncode(msg, '11');
            enc  = nrPolarEncode(msgc, E, nMax, iIL);
            llr  = chan_llr(enc, sigma);
            dec  = nrPolarDecode(llr, K, E, L, nMax, iIL, crcLen);
            rx   = nrCRCDecode(dec, '11');
            errs = errs + sum(rx ~= msg); tot = tot + A;
        end
        ber(p) = errs/tot;
        fprintf('POLAR Eb/N0=%.1f  BER=%.3e\n', ebn0(p), ber(p));
    end
    cpp = read_cpp('cpp_polar.csv');
    fig = figure('Position',[100 100 760 480]);
    semilogy(cpp(:,1), nz(cpp(:,2)), 'o-', 'LineWidth', 2, 'MarkerSize', 6); hold on;
    semilogy(ebn0,     nz(ber),      's--','LineWidth', 2, 'MarkerSize', 6);
    grid on; ylim([1e-5 1]); xlabel('Eb/N0, дБ'); ylabel('BER');
    legend('fec-cpp (C++), плоский SC', 'MATLAB 5G NR (SCL L=8 + CRC)', 'Location','southwest');
    title('Polar N=1024: плоский SC (C++) против 5G NR SCL+CRC (MATLAB)');
    exportgraphics(fig, fullfile(outdir,'polar_compare.png'), 'Resolution', 150);
    writematrix([ebn0(:) ber(:)], 'matlab_polar.csv');
end

% ===== общий график: все шесть кривых =====
function combined_plot(outdir)
    cl = read_cpp('cpp_ldpc.csv');  ml = read_cpp('matlab_ldpc.csv');
    ct = read_cpp('cpp_turbo.csv'); mt = read_cpp('matlab_turbo.csv');
    cp = read_cpp('cpp_polar.csv'); mp = read_cpp('matlab_polar.csv');
    fig = figure('Position',[100 100 860 560]);
    semilogy(cl(:,1),nz(cl(:,2)),'o-','LineWidth',1.8); hold on;
    semilogy(ml(:,1),nz(ml(:,2)),'o--','LineWidth',1.8);
    semilogy(ct(:,1),nz(ct(:,2)),'s-','LineWidth',1.8);
    semilogy(mt(:,1),nz(mt(:,2)),'s--','LineWidth',1.8);
    semilogy(cp(:,1),nz(cp(:,2)),'^-','LineWidth',1.8);
    semilogy(mp(:,1),nz(mp(:,2)),'^--','LineWidth',1.8);
    grid on; ylim([1e-5 1]); xlim([0 4]); xlabel('Eb/N0, дБ'); ylabel('BER');
    legend('LDPC fec-cpp','LDPC MATLAB','Турбо fec-cpp','Турбо MATLAB', ...
           'Polar fec-cpp SC','Polar MATLAB 5G SCL', 'Location','southwest','FontSize',9);
    title('fec-cpp против MATLAB: все три кода');
    exportgraphics(fig, fullfile(outdir,'all_compare.png'), 'Resolution', 150);
end

% ---------- helpers ----------
function llr = chan_llr(cw, sigma)
    tx = 1 - 2*double(cw);              % 0 -> +1, 1 -> -1
    rx = tx + sigma*randn(size(tx));
    llr = 2*rx/sigma^2;                 % + -> бит 0
end

function y = nz(x)
    y = x; y(y<=0) = NaN;               % нули не рисуем на лог-оси
end

function H = load_H(path)
    fid = fopen(path,'r');
    hdr = fscanf(fid, '%d %d', 2); M = hdr(1); N = hdr(2);
    rows = []; cols = [];
    for r = 1:M
        cnt = fscanf(fid, '%d', 1);
        idx = fscanf(fid, '%d', cnt);
        rows = [rows; repmat(r,cnt,1)]; cols = [cols; idx];
    end
    fclose(fid);
    H = sparse(rows, cols, true, M, N);
end

function idx = qpp_indices(K, f1, f2)
    i = (0:K-1)';
    idx = mod(f1*i + f2*i.*i, K) + 1;
end

function data = read_cpp(path)
    data = readmatrix(path);
    data = data(~isnan(data(:,1)), :);
end
