clear;
close all;
clc;

% Setting up the bench scanner
image_size = 16;
detectors_per_side = 12;
measurementWidth = 0.8;

[pixel_coordinates, rayStart, rayEnd] = values(image_size, detectors_per_side);

original_image = make_phantom(image_size, 'shepp');
originalImgVec = original_image(:);

measurement_matrix = make_forward(pixel_coordinates, rayStart, ...
rayEnd, measurementWidth);

[measurement_count, pixel_count] = size(measurement_matrix);

% Make exact measurements: there is no noise in this test.
measurement_vector = measurement_matrix * originalImgVec;

smallLambda = 1e-8;

% Reconstruction using our reg_recon function.
smallLambdaRecon = reg_recon(measurement_matrix, measurement_vector, smallLambda);

% Reconstruction using (A'*A)^(-1)*A'*y, calculated with backslash.
normalEqsRecon = (measurement_matrix' * measurement_matrix) \ ...
(measurement_matrix' * measurement_vector);

% Reconstruction using MATLAB's pseudoinverse, as requested for this check.
reconstruction_pseudo = pinv(measurement_matrix) * measurement_vector;

fprintf('\nTest 1: Small lambda comparisons\n');

fprintf('Difference from normal equations: %.10g\n', ...
norm(smallLambdaRecon - normalEqsRecon));

fprintf('Difference from pinv: %.10g\n\n', ...
norm(smallLambdaRecon - reconstruction_pseudo));


% Test #2: Check that the two regularization formulas agree
regularization_value = 0.1;

% First formula: (A'*A + lambda*I)\(A'*y)
leftSysMatrix  = measurement_matrix' * measurement_matrix + ...
regularization_value * eye(pixel_count);

reconstruction_left_formula = leftSysMatrix \ ...
(measurement_matrix' * measurement_vector);

% Second formula: A'*((A*A' + lambda*I)\y)
rightSysMatrix = measurement_matrix * measurement_matrix' + ...
regularization_value * eye(measurement_count);

reconstruction_right_formula = measurement_matrix' * ...
    (rightSysMatrix \ measurement_vector);

fprintf('Test 2: Difference between regularization formulas\n');
fprintf('Difference: %.10g\n\n', ...
    norm(reconstruction_left_formula - reconstruction_right_formula));

wide_A = measurement_matrix';                       % 256 x 864, wide
wide_y = originalImgVec;
wideRecon = reg_recon(wide_A, wide_y, regularization_value);   
wideCheck = (wide_A'*wide_A + regularization_value*eye(864)) \ (wide_A'*wide_y);
fprintf('Test 2b: wide-matrix branch of reg_recon\n');
fprintf('Difference: %.10g\n\n', norm(wideRecon - wideCheck));

% Test 3: Check one point-spread function against column j of R

% R is the regularized reconstruction matrix: R = A_lambda_dagger * A.
reconstruction_matrix_R = (measurement_matrix'*measurement_matrix + regularization_value*eye(pixel_count)) \ ...
    (measurement_matrix'*measurement_matrix);

pixelNum = 100;

% A(:,j) is the measurement data from a point source at pixel j.
pointMeasurements = measurement_matrix(:,pixelNum);

point_spread_function = reg_recon(measurement_matrix, ...
    pointMeasurements, regularization_value);

fprintf('Test 3: Point-spread function check\n');
fprintf('Difference from column j of R: %.10g\n\n', ...
    norm(point_spread_function - reconstruction_matrix_R(:,pixelNum)));

%% Test 4: Checkpoint calculations

% 2x2 image has pixels stacked as [x1; x2; x3; x4].
checkpoint_A = [1 0 1 0; 0 1 0 1; 1 1 0 0];
first_pixel_vector = [1; 0; 0; 0];
null_vector_g = [1; -1; -1; 1];
checkpoint_measurements = checkpoint_A * first_pixel_vector;

fprintf('Test 4: Hand-checkpoint calculations\n');

% Part (a): calculate A*e1.
fprintf('Part (a), A*e1:\n');
disp(checkpoint_measurements);

% Part (b): check A*g = 0.
fprintf('Part (b), norm(A*g), should be zero:\n');
disp(norm(checkpoint_A * null_vector_g));

% Part (c): use the given value of (A*A')^(-1).
given_AAT_inverse = (1/4) * ...
    [3 1 -2; 1 3 -2; -2 -2 4];

checkpoint_pseudoinverse = checkpoint_A' * given_AAT_inverse;
checkpoint_reconstruction = checkpoint_pseudoinverse * checkpoint_measurements;
checkpoint_reconstruction_image = reshape(checkpoint_reconstruction,2,2);

fprintf('Part (c), norm(A*A_dagger - I), should be zero:\n');
disp(norm(checkpoint_A * checkpoint_pseudoinverse - eye(3)));

fprintf('Part (c), reconstructed point source as a 2-by-2 image:\n');
disp(checkpoint_reconstruction_image);

fprintf('Part (c), norm(A_dagger*A - I), should NOT be zero:\n');
disp(norm(checkpoint_pseudoinverse * checkpoint_A - eye(4)));

% Part (d): check the dot product and shortest-solution identity.
fprintf('Part (d), xhat transpose times g, should be zero:\n');
disp(checkpoint_reconstruction' * null_vector_g);

number_c = 2;
left_side_of_norm_identity = norm(checkpoint_reconstruction + ...
    number_c * null_vector_g)^2;
right_side_of_norm_identity = norm(checkpoint_reconstruction)^2 + ...
    number_c^2 * norm(null_vector_g)^2;

fprintf('Part (d), difference in the norm identity, should be zero:\n');
disp(abs(left_side_of_norm_identity - right_side_of_norm_identity));

% Part (e): check A'*A*g = 0.
fprintf('Part (e), norm(A''*A*g), should be zero:\n');
disp(norm(checkpoint_A' * checkpoint_A * null_vector_g));

% Check the identity (A'*A + lambda*I)*A' = A'*(A*A' + lambda*I).
checkpoint_lambda = 1;
left_checkpoint_matrix  = checkpoint_A' * checkpoint_A + checkpoint_lambda * eye(4);
right_checkpoint_matrix = checkpoint_A * checkpoint_A' + checkpoint_lambda * eye(3);

fprintf('Part (e), difference in the matrix identity, should be zero:\n');
disp(norm(left_checkpoint_matrix * checkpoint_A' - ...
    checkpoint_A' * right_checkpoint_matrix));

% Part (f): using the inverse supplied 
given_regularized_AAT_inverse = (1/21) * ...
    [8 1 -3; 1 8 -3; -3 -3 9];

regularized_checkpoint_reconstruction = checkpoint_A' * ...
    given_regularized_AAT_inverse * checkpoint_measurements;

fprintf('Part (f), regularized reconstruction for lambda = 1:\n');
disp(regularized_checkpoint_reconstruction);

fprintf('Part (f), pseudoinverse residual norm:\n');
disp(norm(checkpoint_A * checkpoint_reconstruction - checkpoint_measurements));

fprintf('Part (f), regularized residual norm:\n');
disp(norm(checkpoint_A * regularized_checkpoint_reconstruction - checkpoint_measurements));

fprintf('Part (f), pseudoinverse solution norm:\n');
disp(norm(checkpoint_reconstruction));

fprintf('Part (f), regularized solution norm:\n');
disp(norm(regularized_checkpoint_reconstruction));

%% Test 5: Compare computation time at p = 32
image_size = 32;
detectors_per_side = 16;
measurementWidth = 0.8;

[pixel_coordinates_32, ray_start_points_32, ray_end_points_32] = ...
    values(image_size, detectors_per_side);

measurement_matrix_32 = make_forward(pixel_coordinates_32, ...
    ray_start_points_32, ray_end_points_32, measurementWidth);

original_image_32 = make_phantom(image_size, 'shepp');
originalImgVec = original_image_32(:);
measurement_vector_32 = measurement_matrix_32 * originalImgVec;

% Time MATLAB's pinv calculation
tic;
reconstruction_pseudo32 = pinv(measurement_matrix_32) * measurement_vector_32;
time_for_pinv = toc;

% Time our regularized reconstruction function with a very small lambda
tic;
reconstruction_reg_recon_32 = reg_recon(measurement_matrix_32, ...
    measurement_vector_32, smallLambda);
time_for_reg_recon = toc;

fprintf('Test 5: Computation time at p = 32\n');
fprintf('pinv time: %.4f seconds\n',time_for_pinv);
fprintf('reg_recon time: %.4f seconds\n\n',time_for_reg_recon);

%% E1: Perfect data on the bench scanner
image_size = 16;
detectors_per_side = 12;
measurementWidths = [0.8 2];

[pixel_coordinates, rayStart, rayEnd] = ...
    values(image_size, detectors_per_side);

original_image = make_phantom(image_size, 'shepp');
originalImgVec = original_image(:);

for width_number = 1:2
    measurementWidth = measurementWidths(width_number);

    measurement_matrix = make_forward(pixel_coordinates, ...
        rayStart, rayEnd, measurementWidth);

    pixel_count = size(measurement_matrix,2);
    % Perfect measurement (noise level nu = 0)
    measurement_vector = measurement_matrix * originalImgVec;

    % Exact pseudoinverse formula for tall matrix with independent columns
    pseudoinverse_matrix = (measurement_matrix' * measurement_matrix) \ ...
        measurement_matrix';

    reconstructed_image_vector = pseudoinverse_matrix * measurement_vector;

    relative_reconstruction_error = ...
        norm(reconstructed_image_vector - originalImgVec) / ...
        norm(originalImgVec);

    reconstruction_matrix_R = pseudoinverse_matrix * measurement_matrix;
    maximum_difference_from_identity = ...
        max(max(abs(reconstruction_matrix_R - eye(pixel_count))));

    fprintf('E1: measurement width = %.2f pixels\n',measurementWidth);
    fprintf('Relative reconstruction error: %.10g\n', ...
        relative_reconstruction_error);
    fprintf('Maximum absolute difference: %.10g\n\n', ...
        maximum_difference_from_identity);
end


%% E2: Noise and Scattering on the Bench Scanner
image_size = 16;
detectors_per_side = 12;
measurementWidths = [0.8 2];
noise_levels = [0.001 0.01 0.05];
number_of_noise_draws = 20;

[pixel_coordinates, rayStart, rayEnd] = ...
    values(image_size, detectors_per_side);

original_image = make_phantom(image_size, 'shepp');
originalImgVec = original_image(:);

for width_number = 1:2
    measurementWidth = measurementWidths(width_number);

    measurement_matrix = make_forward(pixel_coordinates, ...
        rayStart, rayEnd, measurementWidth);

    measurement_count = size(measurement_matrix,1);

    % Calculate A_dagger once for this scanner
    pseudoinverse_matrix = (measurement_matrix' * measurement_matrix) \ ...
        measurement_matrix';

    pseudoinverse_frobenius_norm = norm(pseudoinverse_matrix,'fro');

    fprintf('\nE2: measurement width = %.2f pixels\n',measurementWidth);
    fprintf('Frobenius norm of A_dagger: %.6f\n',pseudoinverse_frobenius_norm);
    fprintf('nu       mean relative error    mean error/nu    mean actual noise error    mean predicted noise error\n');

    for noise_number = 1:3
        noise_level = noise_levels(noise_number);

        relative_errors = zeros(number_of_noise_draws,1);
        error_amplification_values = zeros(number_of_noise_draws,1);
        actual_noise_errors = zeros(number_of_noise_draws,1);
        predicted_noise_errors = zeros(number_of_noise_draws,1);

        for draw_number = 1:number_of_noise_draws
            [noisy_measurements, noise_vector] = measure( ...
                measurement_matrix, originalImgVec, noise_level);

            reconstructed_image_vector = pseudoinverse_matrix * noisy_measurements;

            relative_errors(draw_number) = ...
                norm(reconstructed_image_vector - originalImgVec) / ...
                norm(originalImgVec);

            error_amplification_values(draw_number) = ...
                relative_errors(draw_number) / noise_level;

            actual_noise_errors(draw_number) = ...
                norm(pseudoinverse_matrix * noise_vector);

            rms_noise = norm(noise_vector) / sqrt(measurement_count);
            predicted_noise_errors(draw_number) = ...
                rms_noise * pseudoinverse_frobenius_norm;
        end

        mean_relative_error = mean(relative_errors);
        mean_error_amplification = mean(error_amplification_values);
        mean_actual_noise_error = mean(actual_noise_errors);
        mean_predicted_noise_error = mean(predicted_noise_errors);

        fprintf('%.3f    %.6f              %.6f          %.6f                  %.6f\n', ...
            noise_level, mean_relative_error, mean_error_amplification, ...
            mean_actual_noise_error, mean_predicted_noise_error);
    end
end

% noisy reconstruction for blurry measurements and the largest noise level.
noise_level = 0.05;
[noisy_measurements, ~] = measure(measurement_matrix, originalImgVec, noise_level);
%w = 2 matrices from the last pass of the loop

failed_reconstruction_vector = pseudoinverse_matrix * noisy_measurements;

figure;
subplot(1,2,1);
imagesc(original_image);
axis image;
colorbar;
title('Original Shepp-Logan image');

subplot(1,2,2);
imagesc(reshape(failed_reconstruction_vector,image_size,image_size));
axis image;
colorbar;
title('Noisy reconstruction, w = 2, nu = 0.05');


%% E3: Penalty - bench, clinical
scanner_image_sizes = [16 64 64];
scanner_detector_counts = [12 32 32];
scanner_measurement_widths = [0.8 0.75 3];
scanner_case_names = {'Bench sharp','Clinical sharp','Clinical blurry'};

lambda_values = [0.001 0.01 0.1 1 10 100 1000];
noise_level = 0.01;
number_of_noise_draws = 5;

for scanner_case_number = 1:3
    image_size = scanner_image_sizes(scanner_case_number);
    detectors_per_side = scanner_detector_counts(scanner_case_number);
    measurementWidth = scanner_measurement_widths(scanner_case_number);
    scanner_case_name = scanner_case_names{scanner_case_number};

    [pixel_coordinates, rayStart, rayEnd] = ...
        values(image_size, detectors_per_side);

    original_image = make_phantom(image_size, 'shepp');
    originalImgVec = original_image(:);

    measurement_matrix = make_forward(pixel_coordinates, ...
        rayStart, rayEnd, measurementWidth);

    % threshold and store the clinical matrix as sparse
    if image_size == 64
        measurement_matrix(measurement_matrix < 1e-6) = 0;
        measurement_matrix = sparse(measurement_matrix);
    end

    measurement_count = size(measurement_matrix,1);
    exact_measurements = measurement_matrix * originalImgVec;

    % Generate five noisy measurement vectors.
    noisy_measurements = zeros(measurement_count,number_of_noise_draws);
    noise_vectors = zeros(measurement_count,number_of_noise_draws);

    for draw_number = 1:number_of_noise_draws
        [noisy_measurements(:,draw_number), noise_vectors(:,draw_number)] = ...
            measure(measurement_matrix, originalImgVec, noise_level);
    end

    mean_relative_errors = zeros(length(lambda_values),1);
    blur_errors = zeros(length(lambda_values),1);
    mean_noise_errors = zeros(length(lambda_values),1);
    mean_residual_norms = zeros(length(lambda_values),1);
    mean_noise_norms = zeros(length(lambda_values),1);

    for lambda_number = 1:length(lambda_values)
        lambda = lambda_values(lambda_number);

        % exact data, five noisy data sets, and five noise vectors
        % into one matrix. 
        all_measurement_vectors = ...
            [exact_measurements, noisy_measurements, noise_vectors];

        all_reconstructed_vectors = reg_recon( ...
            measurement_matrix, all_measurement_vectors, lambda);

        % First column: reconstruction from exact data (blur only)
        exact_reconstruction = all_reconstructed_vectors(:,1);
        blur_errors(lambda_number) = ...
            norm(exact_reconstruction - originalImgVec);

        relative_errors_for_this_lambda = zeros(number_of_noise_draws,1);
        noise_errors_for_this_lambda = zeros(number_of_noise_draws,1);
        residual_norms_for_this_lambda = zeros(number_of_noise_draws,1);
        noise_norms_for_this_lambda = zeros(number_of_noise_draws,1);

        for draw_number = 1:number_of_noise_draws
            % Columns 2 - 6: reconstructions from noisy measurements
            noisy_reconstruction = ...
                all_reconstructed_vectors(:,1 + draw_number);

            % Columns 7 - 11: reconstructions from noise vectors 
            noise_only_reconstruction = ...
                all_reconstructed_vectors(:,1 + number_of_noise_draws + draw_number);

            relative_errors_for_this_lambda(draw_number) = ...
                norm(noisy_reconstruction - originalImgVec) / ...
                norm(originalImgVec);

            noise_errors_for_this_lambda(draw_number) = ...
                norm(noise_only_reconstruction);

            residual_norms_for_this_lambda(draw_number) = ...
                norm(measurement_matrix * noisy_reconstruction - ...
                noisy_measurements(:,draw_number));

            noise_norms_for_this_lambda(draw_number) = ...
                norm(noise_vectors(:,draw_number));
        end

        mean_relative_errors(lambda_number) = ...
            mean(relative_errors_for_this_lambda);
        mean_noise_errors(lambda_number) = ...
            mean(noise_errors_for_this_lambda);
        mean_residual_norms(lambda_number) = ...
            mean(residual_norms_for_this_lambda);
        mean_noise_norms(lambda_number) = ...
            mean(noise_norms_for_this_lambda);
    end

    % lambda with minimum true error can be found because the original
    % image is known
    [~, best_lambda_index] = min(mean_relative_errors);
    best_lambda = lambda_values(best_lambda_index);

    fprintf('\nE3: %s, w = %.2f pixels\n',scanner_case_name,measurementWidth);
    fprintf('lambda   mean relative error   blur error   noise error   mean residual   residual/||v||\n');
    for lambda_number = 1:length(lambda_values)
        residual_to_noise_ratio = ...
            mean_residual_norms(lambda_number) / mean_noise_norms(lambda_number);

        fprintf('%.3g        %.6f              %.6f      %.6f          %.6f           %.4f\n', ...
            lambda_values(lambda_number), ...
            mean_relative_errors(lambda_number), ...
            blur_errors(lambda_number), ...
            mean_noise_errors(lambda_number), ...
            mean_residual_norms(lambda_number), ...
            residual_to_noise_ratio);
    end

    fprintf('Lambda with minimum true relative error: %.3g\n',best_lambda);

    % Plot mean relative error against lambda
    figure;
    semilogx(lambda_values,mean_relative_errors,'o-');
    grid on;
    xlabel('lambda');
    ylabel('Mean relative reconstruction error');
    title(['E3 mean relative error: ',scanner_case_name]);

    % blur error and noise error separately
    figure;
    semilogx(lambda_values,blur_errors,'o-');
    hold on;
    semilogx(lambda_values,mean_noise_errors,'s-');
    grid on;
    xlabel('lambda');
    ylabel('Error norm');
    legend('Blur error','Mean noise error');
    ylim([0 2*max(blur_errors)]);
    title(['E3 blur and noise: ',scanner_case_name]);

    % reconstruction for lambda too small, about right, and too large
    example_noisy_measurements = noisy_measurements(:,1);

    reconstruction_lambda_too_small = reg_recon( ...
        measurement_matrix, example_noisy_measurements, lambda_values(1));

    reconstruction_lambda_about_right = reg_recon( ...
        measurement_matrix, example_noisy_measurements, best_lambda);

    reconstruction_lambda_too_large = reg_recon( ...
        measurement_matrix, example_noisy_measurements, lambda_values(end));

    figure;
    subplot(2,2,1);
    imagesc(original_image);
    axis image;
    colorbar;
    title('Original image');

    subplot(2,2,2);
    imagesc(reshape(reconstruction_lambda_too_small,image_size,image_size));
    axis image;
    colorbar;
    title('Lambda too small');

    subplot(2,2,3);
    imagesc(reshape(reconstruction_lambda_about_right,image_size,image_size));
    axis image;
    colorbar;
    title(['About right, lambda = ',num2str(best_lambda)]);

    subplot(2,2,4);
    imagesc(reshape(reconstruction_lambda_too_large,image_size,image_size));
    axis image;
    colorbar;
    title('Lambda too large');
end

%% E4: PSF Atlas - clinical scanner
image_size = 64;
detectors_per_side = 32;
measurementWidth = 0.75;

[pixel_coordinates, rayStart, rayEnd] = ...
    values(image_size, detectors_per_side);

measurement_matrix = make_forward(pixel_coordinates, ...
    rayStart, rayEnd, measurementWidth);

% Apply clinical-scanner threshold and store A as sparse
measurement_matrix(measurement_matrix < 1e-6) = 0;
measurement_matrix = sparse(measurement_matrix);

% one center pixel, one middle-edge pixel, and one corner pixel
% Pixel # = row + (column-1)*image_size.
pixel_rows = [32 1 1];                   % center, mid-edge, corner
pixel_cols = [32 32 1];
pixel_indices_to_show = pixel_rows + (pixel_cols-1)*image_size;

pixel_location_names = {'Center pixel','Mid-edge pixel','Corner pixel'};
lambda_values_for_PSF = [0.1 1 10];

for lambda_number = 1:3
    lambda = lambda_values_for_PSF(lambda_number);

    fprintf('\nE4: lambda = %.2f\n',lambda);
    fprintf('Location          Peak Rjj       RMS spread (pixels)\n');

    figure;

    for location_number = 1:3
        pixel_index = pixel_indices_to_show(location_number);

        pointMeasurements = full(measurement_matrix(:,pixel_index));
        % Reconstruct the point source to get its PSF.
        point_spread_function = reg_recon(measurement_matrix, ...
            pointMeasurements, lambda);

        % peak is the reconstructed value at original pixel
        peak_value = point_spread_function(pixel_index);

        % Squared distance from every pixel center to original pixel
        squared_distances = ...
            (pixel_coordinates(:,1) - pixel_coordinates(pixel_index,1)).^2 + ...
            (pixel_coordinates(:,2) - pixel_coordinates(pixel_index,2)).^2;

        % RMS spread
        squared_PSF_values = point_spread_function.^2;
        rms_spread_pixels = image_size * sqrt( ...
            sum(squared_distances .* squared_PSF_values) / ...
            sum(squared_PSF_values));

        fprintf('%-16s  %.6f       %.6f\n', ...
            pixel_location_names{location_number}, peak_value, rms_spread_pixels);

        subplot(1,3,location_number);
        imagesc(reshape(point_spread_function,image_size,image_size));
        axis image;
        xlim([pixel_cols(location_number)-7, pixel_cols(location_number)+7]);
        ylim([pixel_rows(location_number)-7, pixel_rows(location_number)+7]);
        colorbar;
        title(pixel_location_names{location_number});
    end
end