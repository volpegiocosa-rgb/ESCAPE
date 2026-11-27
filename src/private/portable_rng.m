function R = portable_rng()
%PORTABLE_RNG  Generatore di numeri casuali deterministico e IDENTICO
%              tra MATLAB e Octave.
%
%   Basato su xorshift128 (Marsaglia): usa solo XOR e shift su interi a
%   32 bit, quindi NON dipende dalla semantica di overflow degli interi
%   (che in MATLAB/Octave satura invece di fare wrap-around). Ogni shift a
%   sinistra viene mascherato esplicitamente a 32 bit, garantendo bit-a-bit
%   lo stesso risultato sui due software e su qualunque piattaforma.
%
%   Lo stato e' ESPLICITO (una struct): niente variabili globali/persistent
%   nascoste, cosi' il confronto MATLAB vs Octave e' pulito e ripetibile.
%
%   USO (pattern "modulo": ritorna una struct di handle):
%       R = portable_rng();
%       s = R.seed(42);                 % inizializza lo stato dal seed
%       [u, s] = R.rand(s, 1, 5);       % 5 uniformi in (0,1)
%       [x, s] = R.randn(s, 1, 5);      % 5 gaussiani N(0,1)
%       [k, s] = R.randi(s, 6, 1, 10);  % 10 interi in [1,6]
%
%   Ricorda: passa SEMPRE avanti lo stato 's' restituito, altrimenti
%   riparti dalla stessa sequenza.

    R = struct();
    R.seed  = @prng_seed;
    R.rand  = @prng_rand;
    R.randn = @prng_randn;
    R.randi = @prng_randi;
end

% ----------------------------------------------------------------------
% Costanti dell'algoritmo (nessun "magic number" sparso nel codice)
% ----------------------------------------------------------------------
function m = MASK32()
    m = uint32(4294967295);   % 2^32 - 1
end

% Parametri xorshift128 (shift a, b, c) - valori canonici di Marsaglia
function v = XS_A(); v = 11; end
function v = XS_B(); v =  8; end
function v = XS_C(); v = 19; end

% LCG "Numerical Recipes" usato SOLO per espandere il seed nello stato.
% a*state+c resta < 2^53, quindi e' esatto in doppia precisione su
% entrambi i software (nessuna perdita di bit).
function v = LCG_A(); v = 1664525;    end
function v = LCG_C(); v = 1013904223; end
function v = TWO32();  v = 4294967296; end   % 2^32
function v = WARMUP(); v = 32;         end   % scarti iniziali per mescolare

% ----------------------------------------------------------------------
% Seeding: da un intero -> stato a 4 parole uint32
% ----------------------------------------------------------------------
function s = prng_seed(seedValue, warmup)
    if nargin < 1 || isempty(seedValue)
        seedValue = 0;
    end
    if nargin < 2 || isempty(warmup)
        warmup = WARMUP();   % default nominato, non piu' l'unico valore possibile
    end
    % Porta il seed in [0, 2^32)
    st = mod(floor(double(seedValue)), TWO32());

    w = zeros(1, 4);
    for i = 1:4
        st   = mod(LCG_A() * st + LCG_C(), TWO32());  % esatto in double
        w(i) = st;
    end
    s = struct();
    s.w         = uint32(w);
    s.hasSpare  = false;   % cache per Box-Muller
    s.spare     = 0.0;

    % Evita lo stato tutto-zero (assorbente per xorshift)
    if all(s.w == uint32(0))
        s.w = uint32([1 2 3 4]);
    end

    % Warm-up: scarta le prime uscite per rompere la struttura del seed
    for i = 1:warmup
        [~, s.w] = xs128_next(s.w);
    end
end

% ----------------------------------------------------------------------
% Cuore: prossimo uint32 dalla sequenza xorshift128
% ----------------------------------------------------------------------
function [r, w] = xs128_next(w)
    t  = w(4);
    w(4) = w(3);
    w(3) = w(2);
    w(2) = w(1);
    s0 = w(1);

    % t ^= t << A   (mascherato a 32 bit)
    t = bitxor(t, bitand(bitshift(t,  XS_A()), MASK32()));
    % t ^= t >> B
    t = bitxor(t, bitshift(t, -XS_B()));
    % w0 = s0 ^ (s0 >> C) ^ t
    w(1) = bitxor(bitxor(s0, bitshift(s0, -XS_C())), t);

    r = w(1);
end

% ----------------------------------------------------------------------
% Uniforme in (0,1), aperto ai due estremi (utile per log/rapporti)
% ----------------------------------------------------------------------
function [u, s] = prng_rand(s, m, n)
    if nargin < 2, m = 1; end
    if nargin < 3, n = 1; end
    u = zeros(m, n);
    for j = 1:numel(u)
        [r, s.w] = xs128_next(s.w);
        % (r + 0.5)/2^32  ->  valori in (0,1), mai 0 ne' 1
        u(j) = (double(r) + 0.5) / TWO32();
    end
end

% ----------------------------------------------------------------------
% Gaussiano N(0,1) via Box-Muller (con cache del secondo valore)
% ----------------------------------------------------------------------
function [x, s] = prng_randn(s, m, n)
    if nargin < 2, m = 1; end
    if nargin < 3, n = 1; end
    x = zeros(m, n);
    for j = 1:numel(x)
        if s.hasSpare
            x(j) = s.spare;
            s.hasSpare = false;
        else
            [u1, s] = prng_rand(s, 1, 1);
            [u2, s] = prng_rand(s, 1, 1);
            rmag = sqrt(-2.0 * log(u1));
            ang  = 2.0 * pi * u2;
            x(j)      = rmag * cos(ang);
            s.spare   = rmag * sin(ang);
            s.hasSpare = true;
        end
    end
end

% ----------------------------------------------------------------------
% Interi uniformi in [1, imax]
% ----------------------------------------------------------------------
function [k, s] = prng_randi(s, imax, m, n)
    if nargin < 3, m = 1; end
    if nargin < 4, n = 1; end
    [u, s] = prng_rand(s, m, n);
    k = floor(u * imax) + 1;
end
