#!/usr/bin/env perl
#
# Copyright (c) 2018 German Cancer Research Center (DKFZ).
#
# Distributed under the MIT License (https://opensource.org/licenses/MIT).
#

# count how many / what percentage of somatic SNVs of certain confidence score (default >= 8) are in dbSNP and 1KG

# Fixed 2026-08-12 @kubranarci: I/O error detection (issue #43): autodie for open/close, and an explicit
# read-error check after each read loop (<FH> returns undef on a read error just like at EOF)

use strict;
use warnings;
use autodie;
use IO::Handle;

my $usage = "USAGE: 1.snv file (can be the pre-filtered one from rainfall plots) - optional 2.min score (default 8)\n";
if (@ARGV < 1)
{
	die $usage;
}

my $file = shift;
my $minscore = shift;

unless (defined $minscore)
{
	$minscore = 8;
}
open (my $FH, $file) or die "Could not open $file: $!\n";

# count all, somatic, s. with minconfidence, in dbSNP, in 1KG
my $all = 0;
my $somatic = 0;
my $scored = 0;
my $dbSNP = 0;
my $oneKG = 0;
my $perc_dbSNP = 0;
my $perc_1KG = 0;
my @help = ();


my $header = "";
my ($DBSBP, $KG, $CONFIDENCE, $CLASSIFICATION);

while(!eof($FH)){
	my $line = readline($FH) || die "Could not read line: $?";
	chomp $line;
	if ($line =~ /^#/)
	{
		#print STDOUT "HELLO\n";
		if ($line =~/^#CHROM/){
			chomp $line;

			my @head=split("\t", $line);
			my %col;

			my $i = 0;
			while($i < @head)
			{
				if($head[$i] eq "DBSNP"){
					$col{"DBSNP"} = $i;
					print STDERR "DBSNP in column ", $i+1,"\n";
				}
				if($head[$i] eq "1K_GENOMES"){
					$col{"1K_GENOMES"} = $i;
					print STDERR "1K_GENOMES in column ", $i+1,"\n";
				}
				if($head[$i] eq "RECLASSIFICATION"){
					$col{"RECLASSIFICATION"} = $i;
					print STDERR "RECLASSIFICATION in column ", $i+1,"\n";
				}
				if($head[$i] eq "ANNOTATION_control"){
					$col{"ANNOTATION_control"} = $i;
					print STDERR "ANNOTATION_control in column ", $i+1,"\n";
				}
				if($head[$i] eq "CONFIDENCE"){
					$col{"CONFIDENCE"} = $i;
					print STDERR "CONFIDENCE in column ", $i+1,"\n";
				}
				$i++;
			}

			$DBSBP = $col{"DBSNP"};
			$KG = $col{"1K_GENOMES"};
			$CONFIDENCE = $col{"CONFIDENCE"};
			# classification as in the original workflow: ANNOTATION_control when there is a control,
			# else RECLASSIFICATION. RECLASSIFICATION turns somatic SNVs that are in dbSNP into
			# "SNP_support_germline", so using it with a control dropped exactly the dbSNP SNVs
			$CLASSIFICATION = defined $col{"ANNOTATION_control"} ? $col{"ANNOTATION_control"} : $col{"RECLASSIFICATION"};
			die "No ANNOTATION_control or RECLASSIFICATION column in $file\n" unless defined $CLASSIFICATION;
			die "No CONFIDENCE column in $file\n" unless defined $CONFIDENCE;
		}
	}
	else{
		$all++;
		@help = split ("\t", $line);
		if ($help[$CLASSIFICATION] =~ /somatic/)
		{
			$somatic++;
			if ($help[$CONFIDENCE] >= $minscore)
			{
				$scored++;
				if (defined $DBSBP && $help[$DBSBP] =~ /MATCH=exact/)
				{
					$dbSNP++;
				}
				if (defined $KG && $help[$KG] =~ /MATCH=exact/)
				{
					$oneKG++;
				}
			}
		}
	}
}
die "Error reading $file: $!\n" if $FH->error;  # issue #43
close $FH;

if ($scored > 0)
{
	$perc_dbSNP = sprintf ("%.2f", ($dbSNP/$scored*100));
	$perc_1KG = sprintf ("%.2f", ($oneKG/$scored*100));
	# without the annotation column the counts are unknown, not 0 (#62)
	unless (defined $DBSBP) { warn "No DBSNP column in $file; dbSNP counts reported as NA\n"; $dbSNP = "NA"; $perc_dbSNP = "NA"; }
	unless (defined $KG) { warn "No 1K_GENOMES column in $file; 1000 Genomes counts reported as NA\n"; $oneKG = "NA"; $perc_1KG = "NA"; }
	print "file\tall\tSomatic\tS_with_minscore$minscore\tS_in_dbSNP\tS_in_1KG\tperc_dbSNP\tperc_1KG\n";
	print "$file\t$all\t$somatic\t$scored\t$dbSNP\t$oneKG\t$perc_dbSNP\t$perc_1KG\n";
}
else	# there might be no ...
{
	die "!!! There are no SNVs with confidence >= $minscore in the input, it makes no sense to do further analyses with the current settings on these data!!!\n";
}
exit;
