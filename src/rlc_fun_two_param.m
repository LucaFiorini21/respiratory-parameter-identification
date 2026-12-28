function [y_pred, Hs] = rlc_fun_two_param(p, u, t)
% RLC_FUN_TWO_PARAM  Risposta del modello RLC della meccanica respiratoria
% scritto con i soli due parametri identificabili.
%
%   [y_pred, Hs] = rlc_fun_two_param(p, u, t)
%
%   INPUT
%     p : [LC; RC]   p(1) = L*C [s^2],  p(2) = R*C [s]
%     u : ingresso (pressione Pao) campionato negli istanti t
%     t : vettore dei tempi [s] (passo costante)
%   OUTPUT
%     y_pred : uscita predetta dal modello (pressione alveolare PA)
%     Hs     : funzione di trasferimento (oggetto tf)
%
%   PA(s)/Pao(s) = 1 / (L*C*s^2 + R*C*s + 1) = 1 / (p(1)*s^2 + p(2)*s + 1)
%
%   Rispetto a rlc_fun.m (tre parametri R, L, C) cambia solo il denominatore:
%   la fdt dipende da R, L, C solo attraverso i prodotti L*C e R*C, quindi
%   sono questi i parametri che i dati permettono di stimare.
%
% Procedimento: costruisco la stessa fdt usando direttamente LC e RC come
% coefficienti del denominatore e simulo con lsim.

num = 1;
den = [p(1)  p(2)  1];
Hs  = tf(num, den);

y_pred = lsim(Hs, u, t);
end
