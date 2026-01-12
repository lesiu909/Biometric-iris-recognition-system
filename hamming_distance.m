clear all; close all;

% === ŚCIEŻKA DO KODÓW ===
input_folder = 'C:\Users\MateuszLesiak(263620\Desktop\studia\sem 6\biometria\smdbstd\smdbstd\wyniki_iriscode';
files = dir(fullfile(input_folder, '*_irisCode.mat'));
n = length(files);
if n < 2, error('Za mało plików'); end

% === WCZYTYWANIE ===
iris_real = cell(n,1); iris_imag = cell(n,1); names = strings(n,1);
for i = 1:n
    data = load(fullfile(input_folder, files(i).name));
    iris_real{i} = logical(data.irisCode_real(:));
    iris_imag{i} = logical(data.irisCode_imag(:));
    names(i) = erase(files(i).name, '_irisCode.mat');
end

% === IDENTYFIKATORY OSÓB ===
person_ids = extractBetween(names, 1, 6);

% === OBLICZANIE MACIERZY ODLEGŁOŚCI ===
H_real = zeros(n); H_imag = zeros(n);
for i = 1:n
    for j = 1:n
        H_real(i,j) = sum(xor(iris_real{i}, iris_real{j})) / length(iris_real{i});
        H_imag(i,j) = sum(xor(iris_imag{i}, iris_imag{j})) / length(iris_imag{i});
    end
end
H_avg = (H_real + H_imag) / 2;

% === WIZUALIZACJA MACIERZY ODLEGŁOŚCI HAMMINGA ===
figure('Name','Macierze odległości Hamminga');
subplot(1,3,1)
imagesc(H_real); colorbar; colormap("gray")
title('Hamming (real)');
axis square;
xticks(1:n); yticks(1:n); xticklabels(names); yticklabels(names); xtickangle(45);

subplot(1,3,2)
imagesc(H_imag); colorbar; colormap("gray")
title('Hamming (imag)');
axis square;
xticks(1:n); yticks(1:n); xticklabels(names); yticklabels(names); xtickangle(45);

subplot(1,3,3)
imagesc(H_avg); colorbar; colormap("gray")
title('Hamming (średnia)');
axis square;
xticks(1:n); yticks(1:n); xticklabels(names); yticklabels(names); xtickangle(45);

% === PDF – porównanie rozkładów real / imag / średnia ===
H_types = {H_real, H_imag, H_avg};
H_labels = {'H_{real}', 'H_{imag}', 'H_{średnie}'};
colors = {'b', 'r', 'g'};

x = linspace(0, 1, 1000);
figure('Name','Rozkłady gęstości dla różnych strategii'); hold on;

for h = 1:length(H_types)
    H = H_types{h};
    same_dist = [];
    diff_dist = [];

    for i = 1:n
        for j = 1:n
            if i == j, continue; end
            same = strcmp(person_ids{i}, person_ids{j});
            d = H(i,j);
            if same
                same_dist(end+1) = d;
            else
                diff_dist(end+1) = d;
            end
        end
    end

    mu_same = mean(same_dist);
    sigma_same = std(same_dist);
    mu_diff = mean(diff_dist);
    sigma_diff = std(diff_dist);

    pdf_same = normpdf(x, mu_same, sigma_same);
    pdf_diff = normpdf(x, mu_diff, sigma_diff);

    plot(x, pdf_same, '-', 'Color', colors{h}, 'LineWidth', 1.8, ...
         'DisplayName', [H_labels{h} ' – ta sama osoba']);
    plot(x, pdf_diff, '--', 'Color', colors{h}, 'LineWidth', 1.8, ...
         'DisplayName', [H_labels{h} ' – różne osoby']);
end

title('Rozkłady gęstości odległości Hamminga');
xlabel('Odległość Hamminga');
ylabel('Gęstość prawdopodobieństwa');
legend('Location', 'northeast');
grid on;
hold off;

% === DET DLA KAŻDEJ MACIERZY ===
thresholds = logspace(log10(0.01), log10(0.6), 300);
figure('Name','Krzywe DET'); hold on;

for h = 1:length(H_types)
    H = H_types{h};
    FAR = zeros(size(thresholds));
    FRR = zeros(size(thresholds));

    for k = 1:length(thresholds)
        c = thresholds(k);
        fa = 0; fr = 0; N_same = 0; N_diff = 0;
        for i = 1:n
            for j = 1:n
                if i == j, continue; end
                same = strcmp(person_ids{i}, person_ids{j});
                d = H(i,j);
                if same
                    N_same = N_same + 1;
                    if d > c, fr = fr + 1; end
                else
                    N_diff = N_diff + 1;
                    if d < c, fa = fa + 1; end
                end
            end
        end
        FRR(k) = fr / N_same;
        FAR(k) = fa / N_diff;
    end

    FRR(FRR==0) = 1e-6; FAR(FAR==0) = 1e-6;
    semilogx(FAR, FRR, [colors{h} '-'], 'LineWidth', 1.8, 'DisplayName', H_labels{h});

    [~, idx_best] = min(FAR + FRR);
    c_best = thresholds(idx_best);
    FAR_best = FAR(idx_best);
    FRR_best = FRR(idx_best);
    plot(FAR_best, FRR_best, 'o', 'Color', colors{h}, 'MarkerSize', 7, 'MarkerFaceColor', 'y');
    %text(FAR_best*1.2, FRR_best, sprintf('c=%.3f\nFAR=%.2f%%\nFRR=%.2f%%', ...
     %   c_best, 100*FAR_best, 100*FRR_best), 'Color', colors{h});

    % fprintf('\n=== %s ===\n', H_labels{h});
    % fprintf('Najlepszy próg c = %.3f\n', c_best);
    % fprintf('FAR = %.2f %%\n', 100*FAR_best);
    % fprintf('FRR = %.2f %%\n', 100*FRR_best);
    % fprintf('SUMA = %.2f %%\n', 100*(FAR_best + FRR_best));
end

xlabel('FAR'); ylabel('FRR');
title('Krzywe DET: real, imag, średnia');
grid on;
legend('Location', 'northeast');
set(gca, 'XScale', 'log', 'YScale', 'log');
axis tight;



% === OBLICZANIE MACIERZY ODLEGŁOŚCI ===
H_real = zeros(n); HUJ = zeros(n);
for i = 1:n
    for j = 1:n
       
        HUJ(i,j) = (sum(xor(iris_imag{i}, iris_imag{j})) / length(iris_imag{i})) <= 0.409;
    end
end


figure(4)
imshow(HUJ)


% === METRYKI KLASYFIKACJI (dla części urojonej z progiem 0.409) ===

% Maska: które pary pochodzą od tej samej osoby
same_mask = person_ids == person_ids';     % 1 jeśli ta sama osoba
diff_mask = ~same_mask;                    % 1 jeśli różne osoby

% Macierz decyzji – czy dystans <= próg
threshold = 0.409;
decision_mask = H_imag <= threshold;       % 1 = zaakceptowane, 0 = odrzucone

% Liczenie przypadków
TP = sum(decision_mask(same_mask));        % True Positive – zaakceptowane poprawne pary
FN = sum(~decision_mask(same_mask));       % False Negative – błędnie odrzucone te same osoby
TN = sum(~decision_mask(diff_mask));       % True Negative – poprawnie odrzucone różne osoby
FP = sum(decision_mask(diff_mask));        % False Positive – błędnie zaakceptowane różne osoby

% Obliczenia wskaźników
CRR = TP;                    % Correct Recognition Rate
CAR = TN;                    % Correct Authentication Rejection
FR  = FN;                    % False Rejection
FA  = FP;                    % False Acceptance
CA  = TP + TN;               % Correct Acceptances
CR  = FR + FA;               % Classification Errors

% Wyświetlenie
fprintf('\n=== METRYKI (część urojona, próg %.3f) ===\n', threshold);
fprintf('CRR (True Positive)         = %d\n', CRR);
fprintf('CAR (True Negative)         = %d\n', CAR);
fprintf('FR  (False Negative)        = %d\n', FR);
fprintf('FA  (False Positive)        = %d\n', FA);
fprintf('CA  (Correct Acceptances)   = %d\n', CA);
fprintf('CR  (Classification Errors) = %d\n', CR);
