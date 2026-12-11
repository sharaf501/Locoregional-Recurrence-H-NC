                    
                    
                    if(fit>=0 && fit<=r0*(double)x0/g1){
                        
                        if(mu1>=0 && mu1<u1 && dd>=0 && dd<=(double)x0/N){
                            
                            x1++;
                            x0--;
                            
                        }
                        
                        else if(mu1>=0 && mu1<u1 && dd>=(double)x0/N && dd<(double)x0/N+(double)x2/N){
                            
                            x1++;
                            x2--;
                            
                        }
                        
                        else if(mu1<=1 && mu1>=u1 && dd<=1 && dd>(double)x0/N && dd<(double)x0/N+(double)x2/N){
                            
                            x0++;
                            x2--;
                            
                        }
                        
                        else if(mu1<1 && mu1>u1 && dd<=1 && dd>(double)x0/N+(double)x1/N){
                            
                            x0++;
                            x1--;
                            
                        }
                        
                    }
                    
                    else if(fit>r0*(double)x0/g1 && fit<=r0*(double)x0/g1+r1*(double)x1/g1 && fit<=1){
                        
                        if(mu2>=0 && mu2<u2 && dd>=0 && dd<=(double)x0/N){
                            
                            x2++;
                            x0--;
                            
                        }
                        
                        else if(mu2>=0 && mu2<u2 && dd<=1 && dd>=(double)x0/N+(double)x2/N){
                            
                            x2++;
                            x1--;
                            
                        }
                        
                        else if(mu2<1 && mu2>u2 && dd>0 && dd<=(double)x0/N){
                            
                            x1++;
                            x0--;
                            
                        }
                        
                        else if(mu2<1 && mu2>u2 && dd>=(double)x0/N && dd<(double)x0/N+(double)x2/N){
                            
                            x1++;
                            x2--;
                            
                        }
                        
                    }
                    
                    else if(fit<=1 && fit>r0*(double)x0/g1+r1*(double)x1/g1){
                        
                        if(mu3<1 && mu3>u3 && dd>0 && dd<=(double)x0/N){
                            
                            x2++;
                            x0--;
                            
                        }
                        
                        else if(mu3<1 && mu3>u3 && dd<=1 && dd>=(double)x0/N+(double)x2/N){
                            
                            x2++;
                            x1--;
                            
                        }
                       
                        else if(mu3>0 && mu3<u3){
                            
                            x3++;
                            
                        }
                    }
