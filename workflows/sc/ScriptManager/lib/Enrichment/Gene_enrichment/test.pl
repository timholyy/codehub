       use Statistics::useR;
        use Data::Dumper;

        my $cmd = 'l<-list(a=1:3,b=2:6,c=list(d=c(2,3.4,5.6),e=c(23.3,43.445),f=c(98.8,42.1,"df")));l';
        my $list = eval_R($cmd);
        print $list->getType(), "\n"; #get data type of cmd result
        print $list->getLen(), "\n"; #get number of members of cmd result
        print join "\t", @{$list->getNames()}; print "\n"; #get names(like 'names' in R)
        print Dumper($list->getValue()), "\n"; #Dumped value will help understand how value is returned to Perl.

        my $data = {'val',[1,4,3],'attr',['hello', 'world','universe']};
        my $rvar = Statistics::RData->new('data'=>$data, 'name'=>'test'); #Set a new R data named 'test' in R.
        $cmd='test2<-test;test2$val <- test2$val+5;pdf("pic.pdf");plot(test2$val);dev.off();test2';
        my $res=eval_R($cmd);
        print Dumper($res->getValue()), "\n";