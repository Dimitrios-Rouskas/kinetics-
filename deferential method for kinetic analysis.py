#Εργασία 3
from math import log10
import numpy as np
import matplotlib.pyplot as plt
# Υπολογισμός των κινιτικών παραμέτρων με την μέθοδο των ελαχίστων τετραγόνων στην ακόλουθη συνάρτηση
def calculation_reaction_kinetics(concetration,time):
    n = len(time) - 1
    Dc=np.zeros(n+1) #Διαφορά συγκέντρωσης για δύο διαδοχικές τιμές
    Dt=np.zeros(n+1) #Διαφορά χρόνου για τις δύο ίδιες διαδοχικές τιμές
    Ra=np.zeros(n+1) #Μέση ταχύτητα
    Ca_meso=np.zeros(n+1) #Μέση συγκέντρωση για τις διαδοχικές τιμές συγκέντρωσης
    for i in range(1,len(time)):
        Dc[i]=(concetration[i]-concetration[i-1])
        Dt[i]=(time[i]-time[i-1])
        Ra[i]=(log10(-(Dc[i]/Dt[i]))) #Τεταγμένη (y)
        Ca_m=(concetration[i] + concetration[i - 1])/2
        Ca_meso[i]=(log10(Ca_m)) #Τετμημένη (χ)
 #Υπολογισμός των σταθερών a και b της εξίσωσης y=ax+b όπου y=Ra και x=Ca_meso με την μέθοδο των ελασχίστων τετραγώνων
    y_meso=sum(Ra)/n #Μέση τιμή τεταγμένης (y)
    x_meso=sum(Ca_meso)/n #Μέση τιμή τετμημένης (χ)
    x_square=sum((Ca_meso)**2) #Αθροισμα τετραγόνων τετμημένης
    y_square=sum(Ra**2) #Αθροισμα τετραγόνων τεταγμένης
    yx=sum(Ra*Ca_meso) #Αθροισμα γινομένου τετμημένης επι τεταγμένης
    Sxy=(1/(n-1))*(yx-n*y_meso*x_meso) #Τυπική απόκλιση χ και y
    Sx_square=(1/(n-1))*(x_square-n*(x_meso)**2) #Τυπική απόκλιση χ
    Sy_square=(1/(n-1))*(y_square-n*(y_meso)**2) #Τυπική απόκλιση y
    # Εφαρμογή των ελαχίχτων τετραγόνων
    a=Sxy/Sx_square #Υπολογισμός της κλίσης της ευθείας
    b=y_meso-a*x_meso #Υπολογισμός της σταθεράς της ευθείας
    return a, b
#Κυρίως πρόγραμμα
def main():
  q=int(input("Εισάγεται τον αριθμό των πειραματικών μετρήσεων που λάβατε"))
  time=np.zeros(q) #Χρονικές στιγμές που έγινε λήψη των δεδομένων
  concentration=np.zeros(q) #Συγκεντρώσεις που λήφθηκαν απο το πείραμα
  Ca_theoritiko=[] #Ορισμός της λίστας που θα λάβει τις τιμές της θεωρητικής συγκέντρωσης
  for i in range(0,q):
      print("Για την μέτρηση",i+1)
      z1=float(input("Εισάγεται την συγκέντρωση που μετρήσατε (mol/L)"))
      z2 = float(input("Εισάγεται τον χρόνο που λάβατε την παραπάνω τιμή συγκέντρωσης (min)"))
      concentration[i]=z1
      time[i]=z2
  #Τάξη αντίδρασης
  # κάλεσμα συνάρτησης
  tak=calculation_reaction_kinetics(concentration,time) # Αντιστοιχεί στο a της εξίσωσης ευθείας που είναι η τάξη της αντίδρασης
  #Υπολογισμός της τάξης της αντίδρασης
  taksi=tak[0]
  #Σταθερά ταχύτητας
  #κάλεσμα συνάρτησης
  m=calculation_reaction_kinetics(concentration,time) #Αντιστοιχεί στο b της εξίωσης ευθείας που είναι log10(k)
  #Υπολογισμός της σταθεράς ταχύτητας
  k=10**m[1]
  #Εκτύπωση αποτελεσμάτων
  print("Η τάξη της αντίδρασης είναι με βάση τα πειραματικά δεδομένα που ελήφθησαν είναι:",taksi)
  print("H σταθερά ταχύτηας της αντίδρασης είναι",k,"(mol/(l*s))/(mol/l)^",taksi)
  # Υπολογισμός της θεωρητικής συγκέντρωσης με βάση τις παραπάνω κινητικές παραμέτρους
  for j in range(0,q):
      Ca_theoritiko.append(((concentration[0])**(1-taksi)-(1-taksi)*k*time[j])**(1/(1-taksi))) #Σχέση 2 στο word αρχείο
  #Γραφική παράσταση των θεωρητικών και πειραματικών δεδομένων για σύγκριση με διαφορετιή μορφή των εκάστωτε καμπυλών
  plt.figure(figsize=(10,8)) #Μέγεθος διαγράμματος
  plt.plot(time, concentration, label='Πειραματικά δεδομένα συγκέντρωσης χρόνου', marker='o', color='b', linestyle='--',
           linewidth=3)
  plt.plot(time, Ca_theoritiko, label='Θεωρητικά δεδομένα συγκέντρωσης χρόνου για τις υπολογισμένες κινητικές παραμέτρους', marker='o', color='r',
           linewidth=3)
  plt.xlabel('Χρόνος πειράματος (min)') #Τίτλος άξονα χ
  plt.ylabel('Συγκέντρωση (mol/l)') #Τίτλος άξονα y
  plt.legend(loc='upper right') #Ετικέτες δεδομέων
  plt.xticks(time) #Ορισμός των σημείων του άξονα χ
  plt.yticks(concentration) #Ορισμός των σημείων του άξονα y
  plt.title('Διάγραμμα συγκέντρωσης χρόνου για πειραματικά και θεωρητικά δεδομένα') #Τίτλος γραφήματος
  plt.grid(True) #Εισαγωγή grid
  plt.show() #Εμφάνιση του διαγράμματος
if __name__ == "__main__":
    main()


