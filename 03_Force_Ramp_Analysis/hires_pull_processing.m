function LA_hires_pull_processing(Construct)
%% This function is a first attempt at processing hi-res pulling data
% It will: 
% 1. concatenate the data of a hires file
% 2. save a file which is "mini-like" so it can be called by pulling
% functions Dan, Christian, and Jochem wrote for pulling analysis

% a "mini-like" file is a structure called pdata which includes fields of:
% file- the string of the txt file source- this can be omitted.
% Construct- string to describe experiment
% MyName- the string of the mat file name
% Y_force
% A_distY
% Time
% other variables in mini data that I am not including: A_PsdY, B_PsdY, 
% X_Force, Z_force, B_distY, Status, Afconv, Bfconv, ForceOffset


% a processed file is saved of concatenated variables. It has a _pull.mat
% extension.

% Lisa, 151027


[dfile,dpath] = uigetfile('/Users/Lisa/Desktop/Analysis/062515/pulling/*.mat', 'MultiSelect','on');
if ~iscell(dfile)
    dfile={dfile};
end

for nFile = 1:numel(dfile)
    disp(['Processing ' dfile{nFile}]);
    load([dpath dfile{nFile}]);
    
    
    ncell = length(stepdata.time);
    time_concat =[];
    force_concat=[];
    ext_concat=[];
    
    for i = 1:ncell % hi res traces are divided into cells, need to concatenate.
        time_concat = [time_concat stepdata.time{i}];
        force_concat = [force_concat stepdata.force{i}];
        ext_concat = [ext_concat stepdata.extension{i}];
    end
    
    filt_t=FilterAndDecimate(time_concat, 10);
    filt_f=FilterAndDecimate(force_concat, 10);
    
    scrsz = get(0,'ScreenSize');
    g = figure('Position',[1 scrsz(4) scrsz(3) scrsz(4)]); %make it full screen!
    plot(time_concat, force_concat, 'Color',[0.6 0.6 0.6])
    hold on
    plot(filt_t, filt_f, 'b')
    set(gca, 'FontSize', 16, 'FontWeight', 'bold')
    xlabel('Time (s)')
    ylabel('Force (pN)')
    title('Pulling data at 250 Hz')
    
    %only saving fields we want. Save file with new extension so have original file.
    pdata=struct;
    pdata.Construct = Construct;
    pdata.Time = time_concat';
    pdata.Y_force = double(force_concat');
    pdata.A_distY = double(ext_concat'); % note that this is extension, whereas 
    % mini files have Trap Position here; may need to think about this
    % more, but usually you want extension, not trap position, anyway. Will
    % need to check in downstream code (particularly rip analysis) that it is ok.
    pdata.MyName=dfile{nFile};
    
    save([dpath dfile{nFile}(1:end-4) '_pull.mat'],'pdata');

end