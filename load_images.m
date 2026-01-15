function stack = load_images(path, ext)
   
    
    files = dir(fullfile(path, ['*.', ext]));

    Z = length(files);
    
    if strcmp(ext, 'bmp')
        for k = 1:Z
            stack(:, :, k) = imread(fullfile(path, files(k).name));
        end
    elseif strcmp(ext, 'csv')
        for k = 1:Z
            stack(:, :, k) = readmatrix(fullfile(path, files(k).name));
           
        end
    end
end