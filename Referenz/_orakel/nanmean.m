function m = nanmean(x, dim)
  %% Ersatz fuer die gleichnamige Funktion der MATLAB Statistics Toolbox,
  %% die in Octave fehlt. Wird von checkConv.m fuer das Konvergenzmass
  %% gebraucht. Mittelwert unter Auslassung von NaN.
  if nargin < 2
    if isvector(x)
      dim = find(size(x) > 1, 1);
      if isempty(dim), dim = 1; end
    else
      dim = 1;
    end
  end
  gueltig = ~isnan(x);
  x(~gueltig) = 0;
  anzahl = sum(gueltig, dim);
  anzahl(anzahl == 0) = NaN;
  m = sum(x, dim) ./ anzahl;
end
