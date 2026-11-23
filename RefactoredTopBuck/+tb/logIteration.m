function logIteration(filename, OPT, c, gc, lambda1, volume, ch)
%LOGITERATION Emit exactly one formatted line to console and output file.
    stamp = char(datetime('now','Format','yyyyMMdd_HHmmss'));
    if contains(OPT.opt,'B')
        line = sprintf('It.:%2i | c:%.3e c/c0:%3f | 1/mu1:%.3f | V:%4f | ch:%.4f | %s |\n', ...
            OPT.loop,c,gc,lambda1,volume,ch,stamp);
    else
        line = sprintf('It.:%2i c:%.3f c/c0:%.3f v:%.3f ch:%.4f | %s |\n', ...
            OPT.loop,c,gc,volume,ch,stamp);
    end
    fprintf('%s',line);
    fid = fopen(filename,'a');
    if fid < 0, error('TopBuck:LogWrite','Cannot open iteration log: %s',filename); end
    cleanup = onCleanup(@() fclose(fid)); %#ok<NASGU>
    fprintf(fid,'%s',line);
end
