import sys

"""
Needleman Wunsch global alignment algorithms using Dynamic Programming.
Scoring: match = +1, mismatch = -1, gap = -2.

Usage:
    python input.py <input.csv>

Input CSV:
    Per line: "seq1,seq2".
Output:
    "<aligned_seq1> <aligned_seq2> <score>".

Traceback tie-break bias used here: LEFT > UP > DIAG
"""

#Scoring globals
MATCH = 1
MISMATCH = -1
GAP = -2

#Check if letters a and b are a match 
def miss_or_match(letter_a, letter_b):
  """ Returns MATCH is letters are the same else MISMATCH"""
  if letter_a == letter_b:
    return MATCH
  else:
    return MISMATCH
  
def fill_score_matrix(seq1, seq2):
  
  #Build the score matrix score_matrix for Needleman-Wunsch algorithm 
  #Receives:sequence 1 and sequence 2
  #Returns the DP score matrix without tie-breaking.
  
  seq1_len = len(seq1)
  seq2_len = len(seq2)
  
  #Make empty matrices of size (seq1_len + 1) - (seq2_len + 1) with 0
  score = []
  i = 0
  while i <= seq1_len:
    row_score = [0] * (seq2_len + 1)
    score.append(row_score) #Start creating score matrix
    i+=1
    
  #Initialize first column  F0,i = d*i
  i = 1
  while i <= seq1_len:
    score[i][0] = i * GAP
    i+=1
    
  #Initialize first row F0,j = d*j 
  j = 1
  while j <= seq2_len:
    score[0][j] = j * GAP
    j += 1
    
    
  #Fill the interior with recurrence
  i = 1
  while i <= seq1_len:
    a = seq1[i-1]
    j = 1
    while j <= seq2_len:
      b = seq2[j-1]
      
      #candidates
      diag = score[i-1][j-1] + miss_or_match(a,b) #match/ mismatch
      up = score[i - 1][j] + GAP
      left = score[i][j - 1] + GAP
      
      #store the best score
      winner = left
      if diag > winner:
        winner = diag
      if up > winner:
        winner = up
        
      score[i][j] = winner
      j += 1
    i += 1
    
  return score

def alignment_backtracking(seq1, seq2, score):
  #Rebuild the alignment string using the score matrix
  #Bias: LEFT > UP > DIAG
  #Expects sequence 1, sequence 2 and score
  #Returns the aligned strings
  
  i = len(seq1)
  j = len(seq2)
  aligned1 = []
  aligned2 = []
  
  
  while i > 0 or j > 0:
      
    # Candidates from neighbors: diag (match/mismatch), left (gap in seq1), up (gap in seq2)
    diag = score[i-1][j-1] + miss_or_match(seq1[i-1], seq2[j-1]) if i > 0 and j > 0 else float('-inf')
    left = score[i][j-1] + GAP if j > 0 else float('-inf')
    up = score[i-1][j] + GAP if i > 0 else float('-inf')

    #Check the maximum value
    max_score = max(diag, left, up)
   
    #Check based on bias
    if left == max_score:
      aligned1.append("-")
      aligned2.append(seq2[j-1])
      j -= 1
    elif up == max_score:  
      aligned1.append(seq1[i-1])
      aligned2.append("-")
      i -= 1
    else:
      aligned1.append(seq1[i-1])
      aligned2.append(seq2[j-1])
      i -= 1
      j -= 1
    
  
  aligned1.reverse()
  aligned2.reverse()
  total = score[len(seq1)][len(seq2)]
  return "".join(aligned1), "".join(aligned2), total
        

def needleman_wunsch(seq1, seq2):
  #Build and initialize the scoring matrix
  scoring_matrix = fill_score_matrix(seq1, seq2)
  
  #Calculate the global alignment
  return alignment_backtracking(seq1, seq2, scoring_matrix)
    

def main():
  
  #Check if the correct number of arguments are provided
  if len(sys.argv) != 2:
    sys.exit(1)

  csv_path = sys.argv[1]

  #Open the file and read the contents, else print an error message
  try:
    file = open(csv_path, "r", encoding = "utf-8-sig")
  except:
    print(f"Error: cannot open file:", csv_path)
    sys.exit(1)
    
    
  #Read all the lines from the input file
  lines = file.readlines()
  file.close()
  
  i = 0
  while i < len(lines):
    line = lines[i].strip()
    
    #Skip empty lines
    if line =="":
      i += 1
      continue
    
    #Skip comments that start with '#
    if line[0] == '#':
      i += 1
      continue
    
    #Skip sequence1,sequence2 lines
    if line == "sequence1,sequence2":
      i+=1
      continue
    
    #Find the first cooma in the line 
    comma = line.find(',')
    if comma == -1:
      #No comma found, next line
      i += 1
      continue
    
    #Extract the info on the right and left of the comma
    left = line[0:comma].strip()
    right = line[comma + 1:].strip()
    
    #Normalize
    left_alignment = left.strip().upper()
    right_alignment = right.strip().upper()
    
    #Call the Needleman-Wunsch algorithm to align the two sequences
    aligned_left, aligned_right, score = needleman_wunsch(left_alignment, right_alignment)
    
    #print the results
    print(aligned_left + " " + aligned_right + " " + str(score))
    
    i+= 1

if __name__ == "__main__":
  if len(sys.argv) > 1:
    main()

  
