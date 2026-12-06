function [stop] = VBA_stop(options)
% used to pause the VB inversion from the GUI interactively
% NB: when paused, the inversion allows interactive diagnosis...

stop = 0;
try
    dt = toc(options.tStart);
    if floor(dt./60) == 0
        timeString = [num2str(floor(dt)),' sec'];
    else
        timeString = [num2str(floor(dt./60)),' min'];
    end
    set(options.display.htt,'string',['Elapsed time: ',timeString])
end

try
    hstop = options.display.hstop;
    if ~isempty(hstop) && ishandle(hstop)
        if get(hstop,'value')
            set(hstop,'backgroundColor',[1 0.5 0.5])
            tmp = questdlg('Do you really want to stop VBA?','VBA','yes','no',2);
            if ~isempty(tmp) && isequal(tmp,'yes')
                stop = 1;
            else
                set(hstop,'value',0,'backgroundColor',0.8*[1 1 1]);
            end
        end
        
    end
end


