# Finds the data in the questions that search.sh has saved: text that begins with structure(list( goes to q/, and links to files are listed.
import json,glob,re,html,os
os.makedirs('q',exist_ok=True); seen=set(); n=0
for f in glob.glob('*.json'):
    for q in json.load(open(f)).get('items',[]):
        l=q['link']
        if l in seen: continue
        seen.add(l); b=html.unescape(re.sub(r'<(?!-)[^>]*>','',q['body'])); id=('SO' if 'stackoverflow' in l else 'CV')+str(q['question_id'])
        t=b; k=0; pos=0
        while True:
            i=t.find('structure(list(',pos)
            if i<0: break
            d=0; j=i+9; instr=None
            while j<len(t):
                c=t[j]
                if instr:
                    if c=='\\': j+=1
                    elif c==instr: instr=None
                elif c in '"': instr=c
                elif c=='(': d+=1
                elif c==')':
                    d-=1
                    if d==0: break
                j+=1
            if d==0 and j-i>400: k+=1; open(f'q/{id}_{k}.txt','w').write(t[i:j+1])
            pos=max(j,i+1)
        links=re.findall(r'https?://[^\s"<>)]+(?:csv|RData|rds|txt)\b|https?://(?:gist|raw)[^\s"<>)]+|https?://\S*(?:dropbox|drive\.google)\S+',q['body'])
        calls=re.findall(r'(?:glmer(?:\.nb)?|lmer|glmmTMB)\s*\(.{10,260}',b,re.S)
        if k or links: n+=1; open(f'q/{id}.info','w').write(l+'\n'+html.unescape(q['title'])+'\nblocks '+str(k)+'\nlinks '+' '.join(links)+'\n'+'\n--\n'.join(re.sub(r'\s+',' ',c) for c in calls[:4])+'\n')
print(n)
