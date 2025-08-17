%Clear memory
clear

%Venus mask image and H3K27me3 mask image acquired (smaller image, e.g. 512X512)
%Obrain information of image file
%Area3 data is used for the analysis
fname1A = 'venus_cp_masks.tif';
fname1B = 'nucleus_cp_masks.tif';

%Obtain image information
info1A = imfinfo(fname1A);
info1B = imfinfo(fname1B);
%Number of images in the stack is obrained as "num_images"
num_images1 = numel(info1A);
%Read the first TIF image to "Isize"
Isize1 = imread(fname1A);
%Obtain pixel sizes in X and Y axis of "Isize"
Nsize1 = size(Isize1);

%Prepare 3D matrix for processing
imagebuffer1 = zeros(Nsize1(1), Nsize1(2), num_images1);
imagebuffer1B = zeros(Nsize1(1), Nsize1(2), num_images1);

%Repeat steps for each XY image
for k = 1:num_images1
    %kth image in the stack is stored in the matrix "imagebuffer"
    imagebuffer1(:,:,k) = imread(fname1A, k, 'Info', info1A); %Venus mask
    imagebuffer1B(:,:,k) = imread(fname1B, k, 'Info', info1B); %H3K27me3 mask
end

%%
%Identify each Venus mask and find corresponding H3K27me3 mask
%Start identification of labeled segmented objects
MaxobjN = max(imagebuffer1, [], 'all');
imagebuffer2 = zeros(Nsize1(1), Nsize1(2), num_images1); %Venus mask
imagebuffer2B = zeros(Nsize1(1), Nsize1(2), num_images1); %H3K27me3 mask
N = 0;
for k = 1:MaxobjN
    %Extract kth mask object
    imagebuffer3 = imagebuffer1 == k; %Venus mask
    totalvoxel = sum(imagebuffer3,"all");
    %Judge if object is large enough
    if totalvoxel > 60*60*10
        N = N +1;
        %Add new object for storing
        imagebuffer2 = imagebuffer2 + imagebuffer3*N; %Venus mask
        %Extract kth H3K27me3 mask 
        imagebuffer4 = imagebuffer3.*imagebuffer1B; %H3K27me3 mask
        %Change matrix to vector and remove zero element
        imagevect1 = reshape(imagebuffer4,[],1,1);
        imagevect2 = imagevect1(imagevect1>0);
        %Find most frequent value (correspond to mask number)
        maxval = mode(imagevect2,'all');
        imagebuffer2B = imagebuffer2B + (imagebuffer1B==maxval)*N; %H3K27me3 mask       
    end

end
%%
%Remove nucleus mask from venus mask
imagebuffer2mask = (imagebuffer2 - imagebuffer2B)>0; %Venus mask - H3K27me3 mask
imagebuffer2C = imagebuffer2.*imagebuffer2mask;

%Output the identified multiple nuclear image after image shrinkage
outputFileName1 = 'result_binal_venus.tif'; %Venus mask
outputFileName2 = 'result_binal_nucles.tif'; %H3K27me3 mask
outputFileName3 = 'result_binal_cytoplasm.tif'; %Venus mask - H3K27me3 mask
for k = 1:num_images1
    imwrite(uint16(imagebuffer2(:,:,k)), outputFileName1, 'WriteMode', 'append', 'Compression','none');
    imwrite(uint16(imagebuffer2B(:,:,k)), outputFileName2, 'WriteMode', 'append', 'Compression','none');
    imwrite(uint16(imagebuffer2C(:,:,k)), outputFileName3, 'WriteMode', 'append', 'Compression','none');
end
%%
%Input high resolution nucleus image

%Obrain information of image file (1024X1024)
fname2 = 'H3K27me3.tif';
fname2B = 'MAP2.tif';
%Obtain image information
info2 = imfinfo(fname2);
info2B = imfinfo(fname2B);
%Number of images in the stack is obrained as "num_images"
num_images2 = numel(info2);
%Read the first TIF image to "Isize"
Isize2 = imread(fname2);
%Obtain pixel sizes in X and Y axis of "Isize"
Nsize2 = size(Isize2);

%Prepare 3D matrix for processing
imagebuffer5 = zeros(Nsize2(1), Nsize2(2), num_images2);
imagebuffer5B = zeros(Nsize2(1), Nsize2(2), num_images2);

%Repeat steps for each XY image
for k = 1:num_images2
    %kth image in the stack is stored in the matrix "imagebuffer"
    imagebuffer5(:,:,k) = imread(fname2, k, 'Info', info2); % H3K27me3
    imagebuffer5B(:,:,k) = imread(fname2B, k, 'Info', info2B); % MAP2
end
%%
%Shrink large H3K27me3 image and MAP2 image
imagebuffer5_small = imresize3(imagebuffer5,[Nsize1(1) Nsize1(2) num_images1]); % H3K27me3
imagebuffer5B_small = imresize3(imagebuffer5B,[Nsize1(1) Nsize1(2) num_images1]); % MAP2
%Extract areas using masks
imagebuffer5_ext = imagebuffer5_small.*(imagebuffer2B>0); %%H3K27me3 mask
imagebuffer5B_ext = imagebuffer5B_small.*(imagebuffer2C>0); %Venus mask - H3K27me3 mask

%Output H3K27me3 and MAP2 images after extraction of masked areas
outputFileName4 = 'result_nucleus.tif'; % H3K27me3
outputFileName5 = 'result_cyto.tif'; % MAP2

for k = 1:num_images1
    imwrite(uint16(imagebuffer5_ext(:,:,k)), outputFileName4, 'WriteMode', 'append', 'Compression','none'); % H3K27me3
    imwrite(uint16(imagebuffer5B_ext(:,:,k)), outputFileName5, 'WriteMode', 'append', 'Compression','none'); % MAP2
end

%%
%Expand small size mask image to make large masks
imagebuffer6 = imresize3(imagebuffer2,[Nsize2(1) Nsize2(2) num_images2]); % Venus mask
imagebuffer6B = imresize3(imagebuffer2B,[Nsize2(1) Nsize2(2) num_images2]); % H3K27me3 mask
imagebuffer6C = imresize3(imagebuffer2C,[Nsize2(1) Nsize2(2) num_images2]); % Venus-H3K27me3 mask

%%
%Prepare vectors for data storage
MAP2int = zeros(N, 1);
MAP2sd = zeros(N, 1);
H3Kint = zeros(N, 1);
H3Ksd = zeros(N, 1);
PeakSumB = zeros(N, 1);
PeakSumC = zeros(N, 1);
%%
%Calculate small and large peaks and their ratio
%Process images with gaussian filter
imagebuffer7A = imgaussfilt3(imagebuffer5, 2.5); % H3K27me3 Gauss 2.5
imagebuffer7B = imgaussfilt3(imagebuffer5, 5.0); % H3K27me3 Gauss5.0
%isolate peak positions from gauss filtered images
Peak1B = imregionalmax(imagebuffer7A, 26); % H3K27me3 Gauss 2.5
Peak1C = imregionalmax(imagebuffer7B, 26); % H3K27me3 Gauss5.0
%%
%Calculate intensity, SD, peak number for each cell
%Vectorize the process wherever possible
for k = 1:N
    % Create masks
    Nucmask = imagebuffer6B == k;
    Cytomask = imagebuffer6C == k;
    
    % Apply masks
    H3Kimage = imagebuffer5(Nucmask);
    MAP2image = imagebuffer5B(Cytomask);
    
    % Remove zero elements
    H3Kvect2 = H3Kimage(H3Kimage > 0);
    MAP2vect2 = MAP2image(MAP2image > 0);

    % Calculate mean and standard deviation
    if ~isempty(H3Kvect2)
        H3Kint(k) = mean(H3Kvect2);
        H3Ksd(k) = std(H3Kvect2);
    else
        H3Kint(k) = NaN;
        H3Ksd(k) = NaN;
    end
    
    if ~isempty(MAP2vect2)
        MAP2int(k) = mean(MAP2vect2);
        MAP2sd(k) = std(MAP2vect2);
    else
        MAP2int(k) = NaN;
        MAP2sd(k) = NaN;
    end
    %Isolate peak marked images
    Peak2B  = Peak1B(Nucmask); 
    Peak2C  = Peak1C(Nucmask); 
    %Count number of peaks
    PeakSumB(k) = sum(Peak2B,'all');
    PeakSumC(k) = sum(Peak2C,'all');


k
end

%%
%Make matrix for calculate values and save
Mat = [MAP2int MAP2sd H3Kint H3Ksd PeakSumB PeakSumC];
writematrix(Mat, "MAP2mat.xls");
%%
%Remove rows when large peak number is zero
A = (MAP2int.*PeakSumB)>0;
Mat2 = Mat(A,:);
%Remove rows when H3K27 intensity is less than 700
B = Mat2(:,3) > 700;
Mat3 = Mat2(B,:);
%Calculate correlation 
R1 = corr2(Mat3(:,1),Mat3(:,3));
R2 = corr2(Mat3(:,1),Mat3(:,5));
%%
%Make figures H3K27 intensity vs MAP2 intensity
figure
scatter(Mat3(:,3), Mat3(:,1),'filled','black');
h1 = lsline
h1.LineWidth = 2;
h1.Color = 'r';
xlim([500 2500])
ylim([0 4000])

%Make figures large peak number vs MAP2 intensity
figure
scatter(Mat3(:,5), Mat3(:,1),'filled','black');
h2 = lsline
h2.LineWidth = 2;
h2.Color = 'r';
xlim([0 400])
ylim([0 4000])


%%
%calcurate both R and p
[Ra,Pa] = corrcoef(Mat3(:,1),Mat3(:,3));
[Rb,Pb] = corrcoef(Mat3(:,1),Mat3(:,5));
%%
save('myWorkspace.mat')
%%
%figHandles = findall(groot, 'Type', 'figure');
figHandles = findobj('Type', 'figure');
for i = 1:length(figHandles)
    savefig(figHandles(i), sprintf('Figure%d.fig', i));
end
