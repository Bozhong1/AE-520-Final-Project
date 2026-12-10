function [x, hist] = bisect(fun, a, b, tol)
% Root of fun on [a, b] by bisection; hist keeps the midpoints
fa = fun(a);
if fa*fun(b) > 0
    error('root is not bracketed on [%g, %g]', a, b);
end
hist = [];
while b - a > tol
    c  = (a + b)/2;
    fc = fun(c);
    hist(end+1, 1) = c; %#ok<AGROW>
    if fa*fc <= 0
        b = c;
    else
        a = c;  fa = fc;
    end
end
x = (a + b)/2;
end
