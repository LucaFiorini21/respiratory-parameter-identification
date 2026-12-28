%% ESERCITAZIONE 2a - Identificazione parametrica del modello RLC con fminsearch
% Modellazione e Simulazione di Sistemi Fisiologici - A.A. 2025/2026
%
%  Modello RLC della meccanica respiratoria (ingresso Pao, uscita PA):
%      PA(s)/Pao(s) = 1 / (L*C*s^2 + R*C*s + 1)
%
%  1) Identificazione con i TRE parametri R, L, C (codice di partenza):
%     l'uscita e' riprodotta bene ma R, L, C non sono determinati, perche'
%     la fdt dipende solo dai prodotti L*C e R*C.
%  2) Identificazione con i DUE parametri LC ed RC (richiesta della traccia):
%     il problema diventa ben posto.
%
%  File richiesti: rlc_fun.m, rlc_fun_two_param.m, obj_fun_rlc.m
%  Richiede: Control System Toolbox (tf, lsim)
%  Output: tabelle a video + figure PNG nella cartella figs/
%
% PROCEDIMENTO GENERALE: genero dati sintetici da un paziente "virtuale" RLC con
% rumore; identifico prima R, L, C (problema mal posto) e poi i due prodotti
% LC, RC (problema ben posto) minimizzando con fminsearch la somma dei quadrati
% degli errori; spiego la differenza con i valori singolari della matrice di
% sensibilita' e confronto graficamente dati e modelli.

clear
close all
clc

rng(1)   % seme fisso: il rumore e' lo stesso a ogni esecuzione

%% DATA GENERATION ********************************************************
% Procedimento: definisco il vettore dei tempi e un ingresso a gradino,
% simulo il modello RLC con i parametri "veri" e aggiungo rumore gaussiano
% (seme fisso per la riproducibilita'). Imposto le opzioni di fminsearch.
% (come nei codici di lezione: paziente "virtuale" + rumore gaussiano)

% time vector
T_final = 0.8;
T       = 0.005;
t       = (0:T:T_final)';

% input: step
u = ones(size(t));

% parameter values of the "true" model
R = 0.1;    % resistance  [cm H2O s/L]
L = 0.01;   % inertance   [cm H2O s^2/L]
C = 0.1;    % compliance  [L/cm H2O]
theta_true = [R, L, C];
p_true     = [L*C, R*C];

% noisy output
sigma_noise = 0.05/3;
y = rlc_fun(theta_true, u, t) + sigma_noise*randn(size(t));

% opzioni di fminsearch. I parametri vengono normalizzati sulla stima
% iniziale (q = parametro/stima iniziale, tutti ~1): TolX e' una tolleranza
% assoluta e senza normalizzazione sarebbe troppo larga per L*C ~ 1e-3.
opts = optimset('TolX', 1e-10, 'TolFun', 1e-12, 'MaxIter', 5e3, 'MaxFunEvals', 1e4, 'Display', 'off');

%% 1) TRE PARAMETRI: R, L, C **********************************************
% Procedimento: lancio fminsearch da due stime iniziali diverse, lavorando sui
% parametri normalizzati (q = parametro/stima iniziale). Confronto R, L, C
% stimati con i veri e osservo che i singoli parametri sono sbagliati mentre i
% prodotti L*C e R*C tornano. Lo giustifico calcolando la matrice di
% sensibilita' relativa e i suoi valori singolari: il terzo e' ~0, quindi le
% colonne sono dipendenti e il problema e' mal posto.
% due stime iniziali diverse, per mostrare che il risultato dipende dall'avvio
theta_init_all = [1.5, 0.8, 1.2;
                  0.7, 1.4, 0.6].*theta_true;

fprintf('================ 1) fminsearch con tre parametri (R, L, C) ================\n');
theta_est_all = zeros(size(theta_init_all));
E3 = zeros(size(theta_init_all, 1), 1);
for a = 1:size(theta_init_all, 1)
    scale = theta_init_all(a,:);
    cost  = @(q) obj_fun_rlc(q.*scale, u, t, y, @rlc_fun);
    [q_opt, E3(a), exitflag] = fminsearch(cost, ones(1, 3), opts);
    theta_est_all(a,:) = q_opt.*scale;
    th = theta_est_all(a,:);
    fprintf('\nAvvio %d (exitflag = %d), E = %.6g\n', a, exitflag, E3(a));
    fprintf('%-10s %12s %12s %12s\n', '', 'R', 'L', 'C');
    fprintf('%-10s %12.4g %12.4g %12.4g\n', 'iniziali', theta_init_all(a,:));
    fprintf('%-10s %12.4g %12.4g %12.4g\n', 'stimati',  th);
    fprintf('%-10s %12.4g %12.4g %12.4g\n', 'veri',     theta_true);
    fprintf('%-10s %12.2f %12.2f %12.2f\n', 'err. %',   100*abs(th - theta_true)./theta_true);
    fprintf('prodotti stimati: L*C = %.4g (vero %.4g, err. %.2f %%), R*C = %.4g (vero %.4g, err. %.2f %%)\n', ...
            th(2)*th(3), p_true(1), 100*abs(th(2)*th(3) - p_true(1))/p_true(1), ...
            th(1)*th(3), p_true(2), 100*abs(th(1)*th(3) - p_true(2))/p_true(2));
end

% perche' succede: matrice di sensibilita' S = dy/dtheta (relativa, cioe'
% moltiplicata per i parametri) e suoi valori singolari. Il terzo valore
% singolare e' ~0: le tre colonne sono linearmente dipendenti.
S3 = sensibilita(@rlc_fun, theta_true, u, t);
sv3 = svd(S3);
fprintf('\nValori singolari della sensibilita'' (3 parametri): %s\n', mat2str(sv3', 4));
fprintf('rapporto sigma_max/sigma_min = %.3g  -> problema mal posto\n', sv3(1)/sv3(end));

%% 2) DUE PARAMETRI: LC, RC ***********************************************
% Procedimento: riscrivo il modello in funzione di LC e RC e ripeto il fit con
% fminsearch dalla stessa stima iniziale. Stampo stime ed errori relativi,
% ricalcolo i valori singolari (ora ben separati: problema ben posto) e ricavo
% pulsazione naturale e smorzamento dai parametri stimati.
p_init = [1.5, 0.8].*p_true;

scale = p_init;
cost  = @(q) obj_fun_rlc(q.*scale, u, t, y, @rlc_fun_two_param);
[q_opt, E2, exitflag, out] = fminsearch(cost, ones(1, 2), opts);
p_est = q_opt.*scale;

fprintf('\n================ 2) fminsearch con due parametri (LC, RC) ================\n');
fprintf('exitflag = %d, %d iterazioni, %d valutazioni della funzione, E = %.6g\n', ...
        exitflag, out.iterations, out.funcCount, E2);
fprintf('%-10s %12s %12s\n', '', 'L*C', 'R*C');
fprintf('%-10s %12.4g %12.4g\n', 'iniziali', p_init);
fprintf('%-10s %12.4g %12.4g\n', 'stimati',  p_est);
fprintf('%-10s %12.4g %12.4g\n', 'veri',     p_true);
fprintf('%-10s %12.2f %12.2f\n', 'err. %',   100*abs(p_est - p_true)./p_true);

S2 = sensibilita(@rlc_fun_two_param, p_true, u, t);
sv2 = svd(S2);
fprintf('Valori singolari della sensibilita'' (2 parametri): %s\n', mat2str(sv2', 4));
fprintf('rapporto sigma_max/sigma_min = %.3g  -> problema ben posto\n', sv2(1)/sv2(end));

% grandezze fisiche ricavabili dai due parametri
wn   = 1/sqrt(p_est(1));             % pulsazione naturale [rad/s]
zeta = p_est(2)/(2*sqrt(p_est(1)));  % smorzamento
fprintf('pulsazione naturale = %.2f rad/s (vera %.2f), smorzamento = %.3f (vero %.3f)\n', ...
        wn, 1/sqrt(p_true(1)), zeta, p_true(2)/(2*sqrt(p_true(1))));

%% FIGURE ******************************************************************
% Procedimento: grafico ingresso e uscita rumorosa, il fit a tre parametri dai
% due avvii (stessa curva con terne diverse), il fit a due parametri e la mappa
% della funzione obiettivo nel piano (LC, RC) con stima iniziale, stimata e
% vera; poi salvo tutte le figure in figs/.
figure('Name', 'fmin input output')
subplot(2,1,1)
plot(t, u, 'b', 'linewidth', 2); grid on
title('Input', 'fontsize', 12); ylim([-0.3, 1.3]); set(gca, 'fontsize', 12)
subplot(2,1,2)
plot(t, y, 'm', 'linewidth', 2); grid on
title('Output (con rumore)', 'fontsize', 12); xlabel('Time [s]', 'fontsize', 12); set(gca, 'fontsize', 12)

figure('Name', 'fmin fit tre parametri')
plot(t, y, 'm.', 'MarkerSize', 8); hold on; grid on
plot(t, rlc_fun(theta_est_all(1,:), u, t), 'b',  'linewidth', 2)
plot(t, rlc_fun(theta_est_all(2,:), u, t), 'g--', 'linewidth', 2)
legend('Dati', sprintf('Avvio 1: R=%.3g, L=%.3g, C=%.3g', theta_est_all(1,:)), ...
       sprintf('Avvio 2: R=%.3g, L=%.3g, C=%.3g', theta_est_all(2,:)), 'Location', 'southeast')
xlabel('Time [s]', 'fontsize', 12); set(gca, 'fontsize', 12)
title('Tre parametri: stessa uscita con terne (R, L, C) diverse', 'fontsize', 12)

figure('Name', 'fmin fit due parametri')
plot(t, y, 'm.', 'MarkerSize', 8); hold on; grid on
plot(t, rlc_fun_two_param(p_init, u, t), 'k--', 'linewidth', 1.5)
plot(t, rlc_fun_two_param(p_est,  u, t), 'b',   'linewidth', 2)
legend('Dati', 'Modello, stima iniziale', 'Modello identificato (fminsearch)', 'Location', 'southeast')
xlabel('Time [s]', 'fontsize', 12); set(gca, 'fontsize', 12)
title(sprintf('Due parametri: LC = %.4g, RC = %.4g', p_est), 'fontsize', 12)

% funzione obiettivo nel piano (LC, RC): un solo minimo ben definito
[LCg, RCg] = meshgrid(linspace(0.5, 1.6, 45)*p_true(1), linspace(0.5, 1.6, 45)*p_true(2));
Eg = zeros(size(LCg));
for k = 1:numel(LCg)
    Eg(k) = obj_fun_rlc([LCg(k), RCg(k)], u, t, y, @rlc_fun_two_param);
end
figure('Name', 'fmin funzione obiettivo')
contourf(LCg, RCg, log10(Eg), 25, 'LineColor', 'none'); colorbar; hold on
plot(p_init(1), p_init(2), 'wo', 'MarkerFaceColor', 'w')
plot(p_est(1),  p_est(2),  'rp', 'MarkerFaceColor', 'r', 'MarkerSize', 12)
plot(p_true(1), p_true(2), 'k+', 'MarkerSize', 12, 'LineWidth', 2)
legend('log_{10} E', 'stima iniziale', 'stimato', 'vero', 'Location', 'northeast')
xlabel('L*C [s^2]'); ylabel('R*C [s]'); set(gca, 'fontsize', 12)
title('Funzione obiettivo E(LC, RC)', 'fontsize', 12)

if ~exist('figs', 'dir'), mkdir('figs'); end
figHandles = findobj('Type', 'figure');
for k = 1:numel(figHandles)
    nome = regexprep(regexprep(lower(figHandles(k).Name), '[^a-z0-9]+', '_'), '^_|_$', '');
    exportgraphics(figHandles(k), fullfile('figs', [nome '.png']), 'Resolution', 200);
end

%% FUNZIONI LOCALI *********************************************************
% Procedimento: sensibilita() approssima dy/dpar con il rapporto incrementale
% (perturbazione relativa 1e-6) e lo moltiplica per il parametro, ottenendo la
% matrice di sensibilita' relativa usata per la SVD.
function S = sensibilita(model, par, u, t)
% matrice di sensibilita' relativa: S(:,j) = par(j) * dy/dpar(j)
% (rapporto incrementale con perturbazione relativa 1e-6)
h  = 1e-6;
y0 = model(par, u, t);
S  = zeros(numel(y0), numel(par));
for j = 1:numel(par)
    pp    = par;
    pp(j) = pp(j)*(1 + h);
    S(:,j) = (model(pp, u, t) - y0)/h;
end
end
