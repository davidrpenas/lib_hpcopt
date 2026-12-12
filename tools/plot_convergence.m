function plot_convergence(h5file, outdir)
%PLOT_CONVERGENCE  Convergence plots from a lib_hpcopt results.h5
%
%   plot_convergence('results.h5')            % writes next to the .h5
%   plot_convergence('results.h5', 'figs')    % writes into figs/
%
% Produces (PNG + PDF):
%   convergence_time.{png,pdf}    best objective vs wall-clock time
%   convergence_evals.{png,pdf}   best objective vs number of evaluations
%
% Reads the layout written by src/output/output_hdf5.c:
%   /worker_<i>                                    attrs idp, is_master, VTR...
%   /worker_<i>/convergence/{time,fx,n_eval}       live improvements (may be empty)
%   /worker_<i>/csv/convergence/{Time,BestFx,N_evals}   embedded CSV (slaves)
% Falls back from the live group to the embedded CSV automatically.

if nargin < 2 || isempty(outdir)
    outdir = fileparts(h5file);
    if isempty(outdir), outdir = '.'; end
end
if ~exist(outdir, 'dir'), mkdir(outdir); end

% Fixed categorical order (validated: CVD-safe). Never cycled; dash patterns
% give a second, non-colour encoding of identity.
SERIES = {[0.165 0.471 0.839], [0.922 0.408 0.204], [0.106 0.686 0.478], ...
          [0.929 0.631 0.000], [0.910 0.482 0.643], [0.000 0.514 0.000]};
STYLES = {'-', '--', ':', '-.', '--', '-'};
INK   = [0.106 0.106 0.102];
MUTED = [0.361 0.361 0.345];
GRID  = [0.894 0.894 0.882];

info = h5info(h5file);
W = struct('label', {}, 't', {}, 'fx', {}, 'ne', {}, 'vtr', {});

for k = 1:numel(info.Groups)
    gname = info.Groups(k).Name;                    % '/worker_0'
    if isempty(regexp(gname, '^/worker_\d+$', 'once')), continue; end

    t = readIfAny(h5file, [gname '/convergence/time']);
    fx = readIfAny(h5file, [gname '/convergence/fx']);
    ne = readIfAny(h5file, [gname '/convergence/n_eval']);
    if isempty(fx)                                   % fallback: embedded CSV
        t  = readIfAny(h5file, [gname '/csv/convergence/Time']);
        fx = readIfAny(h5file, [gname '/csv/convergence/BestFx']);
        ne = readIfAny(h5file, [gname '/csv/convergence/N_evals']);
    end
    if isempty(fx), continue; end

    idp = readAttrIfAny(h5file, gname, 'idp', k-1);
    ismaster = readAttrIfAny(h5file, gname, 'is_master', 0);
    lbl = sprintf('rank %d', idp);
    if ismaster, lbl = [lbl ' (master)']; end %#ok<AGROW>

    W(end+1) = struct('label', lbl, 't', t(:), 'fx', fx(:), 'ne', ne(:), ...
                      'vtr', readAttrIfAny(h5file, gname, 'VTR', NaN)); %#ok<AGROW>
end

if isempty(W)
    error('plot_convergence:noData', ...
          'No convergence data in %s (empty groups).', h5file);
end
fprintf('%s: %d worker(s) with convergence data\n', h5file, numel(W));

makePlot(W, 't',  'time (s)',      'convergence_time',  outdir, SERIES, STYLES, INK, MUTED, GRID);
makePlot(W, 'ne', 'evaluations' , 'convergence_evals', outdir, SERIES, STYLES, INK, MUTED, GRID);
end

% ------------------------------------------------------------------------
function makePlot(W, xfield, xlabelStr, fname, outdir, SERIES, STYLES, INK, MUTED, GRID)
keep = arrayfun(@(w) ~isempty(w.(xfield)) && numel(w.(xfield)) == numel(w.fx), W);
W = W(keep);
if isempty(W)
    fprintf('  (no data for %s; skipped)\n', xlabelStr); return
end

f = figure('Visible', 'off', 'Color', 'w', 'Position', [100 100 1150 700]);
ax = axes(f); hold(ax, 'on');

allfx = vertcat(W.fx);
useLog = all(allfx > 0) && (max(allfx) / max(min(allfx), 1e-300) > 50);

for i = 1:numel(W)
    c = SERIES{mod(i-1, numel(SERIES)) + 1};
    s = STYLES{mod(i-1, numel(STYLES)) + 1};
    x = W(i).(xfield); y = W(i).fx;
    [x, o] = sort(x); y = y(o);
    stairs(ax, x, y, s, 'Color', c, 'LineWidth', 2.0, 'DisplayName', W(i).label);
    % direct label: identity is never carried by colour alone
    text(ax, x(end), y(end), ['  ' W(i).label], 'Color', c, 'FontSize', 9, ...
         'VerticalAlignment', 'middle', 'Interpreter', 'none');
end

vtr = NaN;
for i = 1:numel(W), if ~isnan(W(i).vtr), vtr = W(i).vtr; break; end, end
if ~isnan(vtr) && isfinite(vtr) && (~useLog || vtr > 0)
    yline(ax, vtr, ':', 'VTR', 'Color', MUTED, 'LineWidth', 1.2, ...
          'LabelHorizontalAlignment', 'left', 'FontSize', 9);
end

if useLog, set(ax, 'YScale', 'log'); end
xlabel(ax, xlabelStr, 'Color', MUTED, 'FontSize', 10);
ylabel(ax, 'best objective f(x)', 'Color', MUTED, 'FontSize', 10);
title(ax, 'Convergence', 'Color', INK, 'FontSize', 12);
grid(ax, 'on'); ax.GridColor = GRID; ax.GridAlpha = 1; ax.Layer = 'bottom';
ax.XColor = MUTED; ax.YColor = MUTED; ax.FontSize = 9; box(ax, 'off');
legend(ax, 'Location', 'best', 'Box', 'off', 'TextColor', MUTED, 'FontSize', 9);

png = fullfile(outdir, [fname '.png']);
pdf = fullfile(outdir, [fname '.pdf']);
exportgraphics(ax, png, 'Resolution', 150);
exportgraphics(ax, pdf, 'ContentType', 'vector');
fprintf('  escrito %s\n  escrito %s\n', png, pdf);
close(f);
end

% ------------------------------------------------------------------------
function v = readIfAny(h5file, dset)
v = [];
try
    v = double(h5read(h5file, dset));
    v = v(:);
catch
    v = [];
end
end

function v = readAttrIfAny(h5file, loc, name, defaultVal)
try
    v = double(h5readatt(h5file, loc, name));
catch
    v = defaultVal;
end
end
