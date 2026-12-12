#!/usr/bin/perl -w

(($N=(($task,$ic,$fc)=@ARGV))==3) or 
(($N=(($task,$fc)=@ARGV))==2) or die "two or three args not $N please";

sub suresys;

# This version: do all work in the subsidrectory eponymous to the final conditions file 

$stem=$fc;
$stem=~s/\.[^\.]*$//;

-e $stem or mkdir $stem;
-d $stem or die;
suresys("cp $task $stem/task_fhn.dat");
if ($N==3) { 
  suresys("cp $ic $stem/ic.dat");
  -e $ic."gm" and system "cp ".$ic."gm $stem/gmic.dat";
  -e $ic."rf" and system "cp ".$ic."rf $stem/rfic.dat";
} else {
  unlink "$stem/ic.dat"; # in case it was already there
}
chdir $stem or die "could not change directory to $stem"; 

system "rm *.png";

(0==system "fhnride") or die;

chdir "..";
unlink $fc; suresys "ln -s $stem/fc.dat $fc";
unlink $fc."gm"; system "ln -s $stem/gmfc.dat $fc"."gm";
unlink $fc."rf"; system "ln -s $stem/rffc.dat $fc"."rf";

sub suresys {
  my $cmd=shift @_;
  (0==system $cmd) or die "'$cmd' failed: $? - $! - $^E\n";
}
