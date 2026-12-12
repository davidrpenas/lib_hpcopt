% DETERMINISTIC TEST: the update of eLSHADE+'s MF/MCR memories.
%
% Compares the MATLAB rule (elshade_kernel.m, lines 657-667) with the one
% lib_hpcopt implements in Fortran (shade.f90, uptade_adaptive_scheme).
%
% The memory update is isolated because it is deterministic: given the
% vectors of successes (SF, SCR) and the weights, MF and MCR come from a
% closed formula -- the weighted Lehmer mean -- with no randomness involved.
% So it can be compared bit for bit without reproducing the random-number
% sequence of two different languages, which is impossible.
%
% The cases are at the end of the file. The one that matters is case 4: it
% checks whether the terminal value -1 PERSISTS from one update to the next.
% The case names are the row keys of matlab_ref.txt and of
% test_memory_update.f90, so they are kept as they are.

function test_memory_update()
    cases = test_cases();
    fid = fopen('matlab_ref_memory.txt', 'w')  % NOT matlab_ref.txt: that file also holds hand-derived rows (sizes, lpsr, roulette) that this script would destroy; paste the six rows written here into it by hand;
    fprintf(fid, '# case  MF  MCR  (MATLAB reference, elshade_kernel.m)\n');
    for k = 1:numel(cases)
        c = cases(k);
        [MF, MCR] = update_memory(c.SF, c.SCR, c.weights, c.MF_prev, c.MCR_prev);
        fprintf(fid, '%-28s %.17g %.17g\n', c.name, MF, MCR);
        fprintf('%-28s MF=%.17g  MCR=%.17g\n', c.name, MF, MCR);
    end
    fclose(fid);
    fprintf('\nWrote matlab_ref_memory.txt\n');
end


function [MF, MCR] = update_memory(SF, SCR, weights, MF_prev, MCR_prev)
    % LITERAL COPY of elshade_kernel.m lines 657-667. Reproduced as it is,
    % without "improving" it, because it is the reference compared against.
    MF = MF_prev;
    MCR = MCR_prev;
    if not(isempty(SF))
        weights = weights./sum(weights);
        MF = weights'*SF.^2/(weights'*SF);
        if max(SCR) == 0 || MCR_prev == -1
            MCR = -1;
        else
            MCR = weights'*SCR.^2/(weights'*SCR);
        end
    end
end


function c = test_cases()
    % 1. Normal case: ordinary values, a healthy previous memory.
    c(1).name     = 'normal';
    c(1).SF       = [0.5; 0.8; 0.3];
    c(1).SCR      = [0.9; 0.4; 0.6];
    c(1).weights  = [1.0; 2.0; 3.0];
    c(1).MF_prev  = 0.5;
    c(1).MCR_prev = 0.5;

    % 2. Equal weights: the Lehmer mean reduces to sum(x^2)/sum(x).
    c(2).name     = 'pesos_iguales';
    c(2).SF       = [0.2; 0.4; 0.6; 0.8];
    c(2).SCR      = [0.1; 0.3; 0.5; 0.7];
    c(2).weights  = [1.0; 1.0; 1.0; 1.0];
    c(2).MF_prev  = 0.5;
    c(2).MCR_prev = 0.5;

    % 3. Every successful CR is 0 -> the memory becomes terminal (-1).
    c(3).name     = 'scr_todos_cero';
    c(3).SF       = [0.5; 0.7];
    c(3).SCR      = [0.0; 0.0];
    c(3).weights  = [1.0; 1.0];
    c(3).MF_prev  = 0.5;
    c(3).MCR_prev = 0.5;

    % 4. THE DECIDING CASE. The memory was ALREADY -1 and now perfectly valid
    %    successful CRs arrive. In LSHADE (Tanabe & Fukunaga 2014) and in this
    %    MATLAB the terminal value is STICKY: once an entry dies, it stays dead
    %    and keeps producing CR=0. An implementation that returns the Lehmer
    %    mean here instead of -1 has lost that semantics.
    c(4).name     = 'terminal_persiste';
    c(4).SF       = [0.5; 0.7];
    c(4).SCR      = [0.8; 0.9];
    c(4).weights  = [1.0; 1.0];
    c(4).MF_prev  = 0.5;
    c(4).MCR_prev = -1;

    % 5. A single success: the Lehmer mean must give exactly that value.
    c(5).name     = 'un_solo_exito';
    c(5).SF       = 0.37;
    c(5).SCR      = 0.62;
    c(5).weights  = 1.0;
    c(5).MF_prev  = 0.5;
    c(5).MCR_prev = 0.5;

    % 6. Very unequal weights: checks that the small weight barely counts.
    c(6).name     = 'pesos_desiguales';
    c(6).SF       = [0.9; 0.1];
    c(6).SCR      = [0.9; 0.1];
    c(6).weights  = [1e-9; 1.0];
    c(6).MF_prev  = 0.5;
    c(6).MCR_prev = 0.5;
end
