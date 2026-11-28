function [nm, C, S, t] = loadGraceL2(graceDir, opts)
% loadGraceL2 Loads monthly GRACE/GRACE-FO L2 SH coefficients from a folder.
%
% Inputs:
%   graceDir       : Path to folder containing the 251 monthly L2 files
%   opts.N_max     : Maximum spherical harmonic degree to keep (default: 60)
%   opts.RefMode   : TVG reference mode:
%                    "none"  - raw monthly coefficients (default)
%                    "mean"  - remove full-period mean (for A1 and A3)
%                    "first" - remove first epoch t(1) (for A2)
%   opts.CacheFile : Optional path to .mat cache file (e.g., "grace_l2_raw.mat")
%
% Outputs:
%   nm : [M x 2] matrix of [n, m] degree and order pairs
%   C  : [M x T] matrix of C_nm (or delta C_nm) coefficients
%   S  : [M x T] matrix of S_nm (or delta S_nm) coefficients
%   t  : [T x 1] sorted vector of midpoint epochs [decimal year]

    arguments
        graceDir (1,1) string
        opts.N_max (1,1) double = 60
        opts.RefMode (1,1) string {mustBeMember(opts.RefMode, ["none", "mean", "first"])} = "none"
        opts.CacheFile (1,1) string = ""
    end

    % Load raw data from cache if available
    if strlength(opts.CacheFile) > 0 && isfile(opts.CacheFile)
        cached = load(opts.CacheFile, 'nm', 'C_raw', 'S_raw', 't');
        nm    = cached.nm;
        C_raw = cached.C_raw;
        S_raw = cached.S_raw;
        t     = cached.t;
    else
        % Find GRACE files (ignores folders and hidden OS files like .DS_Store)
        files = dir(fullfile(graceDir, '*GRACE*'));
        files = files(~[files.isdir]);
        T = numel(files);
        if T == 0
            error('loadGraceL2:NoFiles', 'No GRACE files found in "%s".', graceDir);
        end

        % Extract midpoint decimal year from last 9 characters of each filename
        t = zeros(T, 1);
        for k = 1:T
            fname = files(k).name;
            t(k) = str2double(fname(end-8:end));
        end

        % Sort chronologically
        [t, sortIdx] = sort(t);
        files = files(sortIdx);

        % Read first file to establish [n, m] ordering and preallocate
        M1 = readmatrix(fullfile(graceDir, files(1).name), "FileType", "text");
        M1 = M1(~any(isnan(M1), 2), :);
        degMask = M1(:, 1) <= opts.N_max;
        nm = M1(degMask, 1:2);

        numCoeffs = size(nm, 1);
        C_raw = zeros(numCoeffs, T);
        S_raw = zeros(numCoeffs, T);
        C_raw(:, 1) = M1(degMask, 3);
        S_raw(:, 1) = M1(degMask, 4);

        % Loop over remaining monthly solutions
        for k = 2:T
            Mk = readmatrix(fullfile(graceDir, files(k).name), "FileType", "text");
            Mk = Mk(~any(isnan(Mk), 2), :);
            Mk = Mk(Mk(:, 1) <= opts.N_max, :);

            % Fast path if [n, m] ordering matches file 1; safe alignment otherwise
            if isequal(Mk(:, 1:2), nm)
                C_raw(:, k) = Mk(:, 3);
                S_raw(:, k) = Mk(:, 4);
            else
                [found, loc] = ismember(nm, Mk(:, 1:2), 'rows');
                C_raw(found, k) = Mk(loc(found), 3);
                S_raw(found, k) = Mk(loc(found), 4);
            end
        end

        % Save raw coefficients to cache if requested
        if strlength(opts.CacheFile) > 0
            save(opts.CacheFile, 'nm', 'C_raw', 'S_raw', 't');
        end
    end

    % Apply requested TVG reference
    switch opts.RefMode
        case "none"
            C = C_raw;
            S = S_raw;
        case "mean"
            C = C_raw - mean(C_raw, 2);
            S = S_raw - mean(S_raw, 2);
        case "first"
            C = C_raw - C_raw(:, 1);
            S = S_raw - S_raw(:, 1);
    end
end
