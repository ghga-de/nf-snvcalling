#!/usr/bin/env perl
#
# Copyright (c) 2018 German Cancer Research Center (DKFZ).
#
# Distributed under the MIT License (https://opensource.org/licenses/MIT).
#

# By Ivo Buchhalter
# Hard coded script to extract snvs in the snv pipeline
# Extracts: somatic snvs -> snvs_PID_somtatic_snvs_conf_?_to_10.vcf
#           somatic coding snvs -> snvs_PID_somtatic_coding_snvs_conf_?_to_10.vcf
#           germline coding snvs -> snvs_PID_germline_coding_snvs_conf_?_to_10.vcf

# Fixed 2026-08-12 @kubranarci: I/O error detection (issue #43): autodie for open/close, and an explicit
# read-error check after each read loop (<FH> returns undef on a read error just like at EOF)

use strict;
use warnings;
use autodie;
use IO::Handle;
use Getopt::Long;

my $infile;
my $minconf=8;
my $region = 0;
my $pid;
my $suffix="";
my $extractsyn = 0;
my $extractNcRNA = 0;
my $bgzip = "bgzip";
my $tabix = "tabix";
GetOptions (	"infile=s"	 		=> \$infile,		# vcf file, can be bgzipped
				"minconf=i"			=> \$minconf,		# minimum confidence score
				"region=s"			=> \$region,		# file with the region when only a region should be extracted
				"ncRNA=i"			=> \$extractNcRNA,	# If non coding RNAs (functional) should be extracted
				"pid=s"				=> \$pid,
				"suffix=s"			=> \$suffix,
				"synonymous=i"		=> \$extractsyn,
				"bgzip=s"			=> \$bgzip,
				"tabix=s"			=> \$tabix,
) or die "Could not get the options!\n";

if($region ne "0" && (!-f $region || $infile !~ /\.gz$/ || !-f $infile.".tbi")){die "region-file: $region is not a valid file or, infile: $infile is not zipped or there is no index for the infile $infile.tbi\n";}
if(!-f $infile){die "The provided infile: $infile is not a valid file\n";}
my $in_fh;
if($region ne "0"){print "Region file provided: $region\n";}

if($region ne "0"){open($in_fh, "$tabix -h $infile -B $region |") or die "Could not open the file with tabix and regions\n";}
elsif($infile =~ /\.gz$/){ open($in_fh, "zcat $infile |") or die "Could not open the infile: $infile\n"; }
else{open($in_fh, '<', $infile) or die "Could not open the infile: $infile\n";}

my $outsom = $pid."_somatic_snvs_conf_".$minconf."_to_10".$suffix.".vcf";
my $outsomcod = $pid."_somatic_functional_snvs_conf_".$minconf."_to_10".$suffix.".vcf";
my $outgermcod = $pid."_germline_functional_snvs_conf_".$minconf."_to_10".$suffix.".vcf";
my $outsyn = $pid."_somatic_functional_and_synonymous_snvs_conf_".$minconf."_to_10".$suffix.".vcf";
my $outNcRNA = $pid."_somatic_functional_ncRNA_snvs_conf_".$minconf."_to_10".$suffix.".vcf";

open(SOM, ">$outsom") or die "Could not open the file $outsom\n";
open(COD, ">$outsomcod") or die "Could not open the file $outsomcod\n";
open(GER, ">$outgermcod") or die "Could not open the file $outgermcod\n";
if($extractsyn == 1){open(SYN, ">$outsyn") or die "Could not open the file $outsyn\n";}
if($extractNcRNA == 1){open(NCRNA, ">$outNcRNA") or die "Could not open the file $outNcRNA\n";}

my $head;
while (<$in_fh>) {
	chomp;
	$head=$_;
	last if($_ =~ /^#CHR/);
}
die "Error reading $infile: $!\n" if $in_fh->error;  # issue #43
print STDERR "NOTE: The reading of the VCF will end with a broken pipe error, because we only read the header and then stop.\n";
{
	no autodie 'close';
	close $in_fh;
}

my @header=split("\t", $head);
my %col;

my $i = 0;
while($i < @header)
{
	if($header[$i] eq "EXONIC_CLASSIFICATION"){$col{"EXONIC_CLASSIFICATION"} = $i; print "EXONIC_CLASSIFICATION in column ", $i+1,"\n";}
	if($header[$i] eq "ANNOVAR_FUNCTION"){$col{"ANNOVAR_FUNCTION"} = $i; print "ANNOVAR_FUNCTION in column ", $i+1,"\n";}
	if($header[$i] eq "RECLASSIFICATION"){$col{"RECLASSIFICATION"} = $i; print "RECLASSIFICATION in column ", $i+1,"\n";}
	if($header[$i] eq "ANNOTATION_control"){$col{"ANNOTATION_control"} = $i; print "ANNOTATION_control in column ", $i+1,"\n";}
	if($header[$i] eq "CONFIDENCE"){$col{"CONFIDENCE"} = $i; print "CONFIDENCE in column ", $i+1,"\n";}
	if($header[$i] eq "VEP_TRANSCRIPTS"){$col{"VEP_TRANSCRIPTS"} = $i; print "VEP_TRANSCRIPTS in column ", $i+1,"\n";}
	$i++;
}

my $control_exist = exists $col{"ANNOTATION_control"};

print SOM $head, "\n";
print COD $head, "\n";
print GER $head, "\n";
if($extractsyn == 1){print SYN $head, "\n";}
if($extractNcRNA == 1){print NCRNA $head, "\n";}

if($region ne "0"){open($in_fh, "$tabix $infile -B $region |") or die "Could not open the file with tabix and regions\n";}
elsif($infile =~ /\.gz$/){open($in_fh, "zcat $infile |") or die "Could not open the infile: $infile\n";}
else{open($in_fh, '<', $infile) or die "Could not open the infile: $infile\n";}

while (<$in_fh>) {
	chomp;
	next if($_ =~ /^#/);
	my @line = split("\t", $_);
	next if($line[$col{"CONFIDENCE"}] < $minconf);
	# ANNOVAR and/or VEP columns: missing ones (annotation_tool vep or annovar only) are empty
	my $annovar = defined $col{"ANNOVAR_FUNCTION"} && defined $line[$col{"ANNOVAR_FUNCTION"}] ? $line[$col{"ANNOVAR_FUNCTION"}] : "";
	my $exonic  = defined $col{"EXONIC_CLASSIFICATION"} && defined $line[$col{"EXONIC_CLASSIFICATION"}] ? $line[$col{"EXONIC_CLASSIFICATION"}] : "";
	my $vep     = defined $col{"VEP_TRANSCRIPTS"} && defined $line[$col{"VEP_TRANSCRIPTS"}] ? $line[$col{"VEP_TRANSCRIPTS"}] : "";
	if((($control_exist && $line[$col{"ANNOTATION_control"}] eq "somatic") || (!$control_exist && $line[$col{"RECLASSIFICATION"}] =~ "somatic")) && $line[$col{"RECLASSIFICATION"}] !~ /lowCov_SNP_support_germline/){
	    print SOM $_, "\n";
	}
	if((($control_exist && $line[$col{"ANNOTATION_control"}] eq "somatic") || (!$control_exist && $line[$col{"RECLASSIFICATION"}] =~ "somatic")) && $line[$col{"RECLASSIFICATION"}] !~ /lowCov_SNP_support_germline/ && $annovar !~ /ncRNA/ && ($exonic =~ /nonsynonymous/ || $exonic =~ /stopgain/ || $exonic =~ /stoploss/ || $annovar =~ /splicing/ || $vep =~ /:HM_IMP/)){
		print COD $_, "\n";
	}
	if($extractNcRNA == 1 && (($control_exist && $line[$col{"ANNOTATION_control"}] eq "somatic") || (!$control_exist && $line[$col{"RECLASSIFICATION"}] =~ "somatic")) && $line[$col{"RECLASSIFICATION"}] !~ /lowCov_SNP_support_germline/ && ($annovar =~ /ncRNA_exonic/ || $annovar =~ /ncRNA_splicing/)){
		print NCRNA $_, "\n";
	}
	if($extractsyn == 1 && (($control_exist && $line[$col{"ANNOTATION_control"}] eq "somatic") || (!$control_exist && $line[$col{"RECLASSIFICATION"}] =~ "somatic")) && $line[$col{"RECLASSIFICATION"}] !~ /lowCov_SNP_support_germline/ && ($exonic =~ /^synonymous/ )){
		print SYN $_, "\n";
	}

	if((($control_exist && $line[$col{"ANNOTATION_control"}] eq "germline") || (!$control_exist && $line[$col{"RECLASSIFICATION"}] =~ "SNP_support_germline")) && $annovar !~ /ncRNA/ && ($exonic =~ /nonsynonymous/ || $exonic =~ /stopgain/ || $exonic =~ /stoploss/ || $annovar =~ /splicing/ || $vep =~ /:HM_IMP/)){
		print GER $_, "\n";
	}
}
die "Error reading $infile: $!\n" if $in_fh->error;  # issue #43
# the whole file was read, so a failed zcat/tabix (e.g. truncated .vcf.gz) is reported here
{
	no autodie 'close';
	close $in_fh or die "Error reading $infile: " . ($! || "exit status " . ($? >> 8)) . "\n";
}
close SOM;
close COD;
close GER;
