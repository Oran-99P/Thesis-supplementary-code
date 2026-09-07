#!/usr/bin/env perl
use strict;
use warnings;

# Usage:
#   perl MergeFeatures_together_oran.pl <TAGGED_LIST_DIR> <BAM_BASE_DIR>
#
# Example:
#   perl MergeFeatures_together_oran.pl \
#     /home/user/oranpo/Tbrucei/databases/Grumpy/Sequencing_WIS_Dec2025/03_genomic_feature_merging \
#     /home/user/oranpo/Tbrucei/databases/Grumpy/Sequencing_WIS_Dec2025/02_smalt68_bam

my %hash = ();
my %libs = ();
my $SAMTOOLS = "/home/private/packages/samtools-1.6/samtools";

my $path        = $ARGV[0] // '';
my $bam_base    = $ARGV[1] // '';

die "Usage: perl $0 <TAGGED_LIST_DIR> <BAM_BASE_DIR>\n" unless (-d $path && -d $bam_base);

opendir(my $dh, $path) or die "cannot open directory: $path\n";
my @docs = grep(/tagged\.list$/, readdir($dh));
closedir($dh);

# Ensure we read the tagged.list files from $path even if we run elsewhere
foreach my $file (@docs) {
    my $full_list = "$path/$file";

    my ($entry, $rest) = split(/_vs_/, $file, 2);
    # Fallback in case filename doesn't contain _vs_
    $entry //= $file;
    $entry =~ s/\.tagged\.list$//;

    # Read tagged.list
    $libs{$entry} = 1;
    open(my $in, '<', $full_list) or die "cannot open $full_list\n";
    while (my $line = <$in>) {
        chomp($line);
        $line =~ s/^\s+//g;
        next if $line eq '';

        my ($num, $feature) = split(/\s+/, $line, 2);
        next unless defined $num && defined $feature;

        if ($feature =~ /\;/) {
            # multiple features
            if ($feature =~ /YB\:Z\:3pUTR\;5pUTR/) { next; }
            elsif ($feature =~ /sno/) {
                $hash{"YB:Z:sno"}{$entry} += $num;
            }
            elsif ($feature =~ /tRNA/) {
                $hash{"YB:Z:tRNA"}{$entry} += $num;
            }
            elsif ($feature =~ /UsnRNA/) {
                $hash{"YB:Z:UsnRNA"}{$entry} += $num;
            }
            elsif ($feature =~ /rRNA/) {
                $hash{"YB:Z:rRNA"}{$entry} += $num;
            }
            elsif ($feature =~ /misc/) {
                $hash{"YB:Z:misc"}{$entry} += $num;
            }
            elsif ($feature =~ /cds/) {
                $hash{"YB:Z:cds"}{$entry} += $num;
            }
            elsif ($feature =~ /TBsRNA/ || $feature =~ /other_sRNA/) {
                $hash{"YB:Z:TBsRNA"}{$entry} += $num;
            }
            else {
                print STDERR "Unclassified multi-feature: $feature\n";
            }
        } else {
            # single feature
            $hash{$feature}{$entry} = $num;
        }
    }
    close($in);

    # BAM path in your current hierarchy:
    #   <BAM_BASE_DIR>/<SAMPLE>/<SAMPLE>.sorted.bam
    my $bam = "$bam_base/$entry/$entry.sorted.bam";

    if (!-f $bam) {
        print STDERR "WARNING: BAM not found for $entry: $bam\n";
        next;
    }

    # For single-end: take total reads from first line of samtools flagstat:
    # e.g. "12345678 + 0 in total (QC-passed reads + QC-failed reads)"
    open(my $bamfh, "$SAMTOOLS flagstat '$bam' |") or die "cannot run samtools flagstat on $bam\n";

    my $total;
    while (my $l = <$bamfh>) {
        chomp($l);
        if ($l =~ /^(\d+)\s+\+\s+\d+\s+in\s+total/) {
            $total = $1;
            last;
        }
    }
    close($bamfh);

    if (defined $total) {
        $hash{'Z:TOTAL'}{$entry} = $total;
    } else {
        print STDERR "WARNING: Could not parse TOTAL from flagstat for $entry ($bam)\n";
    }
}


# print header libs once
################## PRINT OUT FEATURE TABLE
my @all_libs = sort keys %libs;

print "Feature\t", join("\t", @all_libs), "\n";

foreach my $f (sort keys %hash) {
    print $f;
    foreach my $lib (@all_libs) {
        my $v = defined $hash{$f}{$lib} ? $hash{$f}{$lib} : 0;
        print "\t", $v;
    }
    print "\n";
}
