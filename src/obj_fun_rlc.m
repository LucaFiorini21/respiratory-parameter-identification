function E = obj_fun_rlc(par, u, t, y, model)
% OBJ_FUN_RLC  Funzione obiettivo (minimi quadrati) minimizzata da fminsearch.
%
%   E = obj_fun_rlc(par, u, t, y, model)
%
%   par   : parametri del modello ([R L C] per @rlc_fun, [LC RC] per @rlc_fun_two_param)
%   u, t  : ingresso e tempi
%   y     : uscita misurata
%   model : handle della funzione del modello (@rlc_fun oppure @rlc_fun_two_param)
%   E     : 1/2 * somma dei quadrati dell'errore e = y_pred - y
%
% Procedimento: simulo il modello con i parametri dati, calcolo il residuo
% rispetto ai dati e restituisco meta' della somma dei quadrati.

y_pred = model(par, u, t);
e      = y_pred - y;
E      = 1/2*sum(e.^2);
end
