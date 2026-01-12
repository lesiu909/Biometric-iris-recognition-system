clear all; close all;
% Wczytanie rzeczywistego obrazu oka
zdj = imread('SV003L03.bmp'); % Podaj swoją ścieżkę
zdj = rgb2gray(zdj);
% Wyświetlenie obrazu
figure(1);
imagesc(zdj);
colormap("gray");
title("Rzeczywiste oko");
axis image
% Wygładzanie obrazka filtrem Gaussa
sigma = 4;
rozmiar = 6 * sigma + 1;
[xg, yg] = meshgrid(-floor(rozmiar/2):floor(rozmiar/2));
gaussKernel = exp(-(xg.^2 + yg.^2) / (2 * sigma^2));
gaussKernel = gaussKernel / sum(gaussKernel(:));
zdj_gauss = conv2(double(zdj), gaussKernel, 'same');
% Definicja filtrów gradientu
Gx = [-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,1,1,1,1,1,1,1,1,1,1];
Gy = Gx';
% Obliczenie gradientów
grad_x = filter2(Gx, zdj_gauss);
grad_y = filter2(Gy, zdj_gauss);
gradient = sqrt(25*(grad_x.^2) + (grad_y.^2)*0.65);
% Normalizacja gradientu
HS = gradient;
HS_norm = (HS - min(HS(:))) / (max(HS(:)) - min(HS(:)));
% Wyrównanie histogramu
nLevels = 256;
[counts, edges] = histcounts(HS, nLevels);
cdf = cumsum(counts) / sum(counts);
HS_eq = interp1(edges(1:end-1), cdf, HS, 'linear');
HS_eq(isnan(HS_eq)) = 0;
HS = HS_eq;
% Progowanie gradientu – usuwa tło
threshold = 0.77;
HS(HS < threshold) = 0;
% Wyświetlenie
figure(2);
subplot(121);
imagesc(HS_norm); colormap gray;
title("Wykrywanie krawędzi (gradient)");
subplot(122);
imagesc(HS); colormap gray;
title("Wyrównany i progowany gradient");
% Parametry do detekcji
r_pupil_min = 57;
r_pupil_max = 115;
r_iris_min = 260;
r_iris_max = 330;
step_r = 5;
step_theta = 5;
[rows, cols] = size(zdj);
%% === DETEKCJA ŹRENICY ===
bestSum_pupil = -inf;
for r = r_pupil_min:step_r:r_pupil_max
 for i = 1:rows
 for j = 1:cols
 suma = 0;
 for theta = 0:step_theta:355
 x2 = round(i + r * cosd(theta));
 y2 = round(j + r * sind(theta));
 if x2 > 1 && x2 <= rows && y2 > 1 && y2 <= cols
 suma = suma + HS(x2, y2);
 end
 end
 if suma > bestSum_pupil
 bestSum_pupil = suma;
 y_pupil = i;
 x_pupil = j;
 r_pupil = r;
 end
 end
 end
end
%% === DETEKCJA TĘCZÓWKI ===
bestSum_iris = -inf;
for r = r_iris_min:step_r:r_iris_max
 for i = 1:rows
 for j = 1:cols
 suma = 0;
 for theta = 0:step_theta:355
 x2 = round(i + r * cosd(theta));
 y2 = round(j + r * sind(theta));
 if x2 > 1 && x2 <= rows && y2 > 1 && y2 <= cols
 suma = suma + HS(x2, y2);
 end
 end
 if suma > bestSum_iris
 bestSum_iris = suma;
 y_iris = i;
 x_iris = j;
 r_iris = r;
 end
 end
 end
end
%% === RYSOWANIE WYNIKÓW ===
theta = linspace(0, 2*pi, 360);
figure(3);
imagesc(zdj); colormap gray;
title("Daugman - wykryta źrenica i tęczówka");
hold on;
plot(x_pupil + r_pupil * cos(theta), y_pupil + r_pupil * sin(theta), 'r',
'LineWidth', 2);
plot(x_iris + r_iris * cos(theta), y_iris + r_iris * sin(theta), 'g', 'LineWidth',
2);
hold off;
%% === WYCIĘCIE I NORMALIZACJA TĘCZÓWKI ===
theta = linspace(0, 2*pi, 360);
radii = linspace(r_pupil, r_iris, 128);
[thetaGrid, radiiGrid] = meshgrid(theta, radii);
x = x_pupil + radiiGrid .* cos(thetaGrid);
y = y_pupil + radiiGrid .* sin(thetaGrid);
normalizedIris = interp2(double(zdj), x, y, 'linear', 0);
%% === FILTR GABORA ===
lambda = 8; theta_gabor = 0; gamma = 0.5; psi = 0;
gaborSize = 8;
[xg, yg] = meshgrid(-floor(gaborSize/2):floor(gaborSize/2));
xPrime = xg * cos(theta_gabor) + yg * sin(theta_gabor);
yPrime = -xg * sin(theta_gabor) + yg * cos(theta_gabor);
gaborFilter = exp(-(xPrime.^2 + gamma^2 * yPrime.^2) / (2 * sigma^2)) .* ...
exp(1i * (2 * pi * xPrime / lambda + psi));
filteredIris = conv2(double(normalizedIris), gaborFilter, 'same');
%% === KONWERSJA NA KOD IRYSU ===
realPart = real(filteredIris) >= 0;
imagPart = imag(filteredIris) >= 0;
%% === SEGMENTACJA ===
[h, w] = size(realPart);
segH = h / 16; segW = (w - 1) / 256;
mean_real = zeros(1, 16*256);
mean_imag = zeros(1, 16*256);
for i = 1:16
 for j = 1:256
 idx = (i-1)*256 + j;
 r1 = round((i - 1) * segH) + 1;
 r2 = round(i * segH);
 c1 = round((j - 1) * segW) + 1;
 c2 = round(j * segW);
 segment_real = realPart(r1:r2, c1:c2);
 segment_imag = imagPart(r1:r2, c1:c2);
 mean_real(idx) = mean(segment_real(:));
 mean_imag(idx) = mean(segment_imag(:));
 end
end
%% === BINARYZACJA I ZAPIS ===
binary_real = mean_real > mean(mean_real);
binary_imag = mean_imag > mean(mean_imag);
irisCode_real = reshape(binary_real, 1, []);
irisCode_imag = reshape(binary_imag, 1, []);
%% === WYSWIETLENIE
figure(4);
imagesc(normalizedIris); colormap gray;
title('rubber-sheet');
figure(5)
imshow(abs(filteredIris), []);
title("Tęczówka po filtrze Gabor'a");
%% === WYSWIETLENIE KODU Z GABORA PRZED SEGMENTACJĄ ===
figure(6);
subplot(211);
imagesc(realPart); colormap gray;
title('Kod Gabor (real part)');
subplot(212);
imagesc(imagPart); colormap gray;
title('Kod Gabor (imag part)');
%% === WYSWIETLENIE EFEKTU KONCOWEGO ===
figure(7);
subplot(2,1,1);
imagesc(reshape(binary_real, 16, 256)); colormap gray;
title('Ostateczny kod irysu - część rzeczywista');
subplot(2,1,2);
imagesc(reshape(binary_imag, 16, 256)); colormap gray;
title('Ostateczny kod irysu - część urojona');